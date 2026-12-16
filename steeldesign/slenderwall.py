"""Slender concrete wall, out-of-plane (tilt-up or cast-in-place panel) per ACI 318-19 Section 11.8.

Model: a vertical strip, pinned at the base and at the roof, with an optional parapet above the
roof support. Roof or ledger loads act at an eccentricity from the wall centreline; wind and
seismic act as uniform pressure. The design section is at mid-height.

For every ASCE 7-22 strength combination: Pu at mid-height, Mua, Ase,w, c, Icr, the magnified
moment Mu (Eq. 11.8.3.1d), φMn with the axial load, and the 11.8.1.1 conditions. Service
deflection follows 11.8.4 with the second-order moment found by iteration.

Units: kip, inch, ksi internally. Inputs: heights in ft, thickness in inches, f'c in psi,
roof loads in plf of wall, pressures in psf. Results are for the design strip width.

The panel load model in this file (panel_loads, combo_actions) is shared with masonrywall.py.
"""
from __future__ import annotations

import math

from .combos import strength_combos
from .common import DesignError, num, check, limit, Steps

BARS = {"#3": (0.375, 0.11), "#4": (0.5, 0.20), "#5": (0.625, 0.31), "#6": (0.75, 0.44), "#7": (0.875, 0.60),
        "#8": (1.0, 0.79), "#9": (1.128, 1.00), "#10": (1.27, 1.27), "#11": (1.41, 1.56)}
ES = 29000.0
AXIAL_TYPES = ("D", "Lr", "L", "S")


def bar(size, label):
    s = str(size).strip()
    if not s.startswith("#"):
        s = "#" + s
    if s not in BARS:
        raise DesignError(f"{label}: unknown bar size '{size}'.")
    return s, BARS[s][0], BARS[s][1]


def beta1(fc):
    return min(0.85, max(0.65, 0.85 - 0.05 * (fc - 4000) / 1000))


# ------------------------------------------------------------------ shared panel load model
def panel_loads(model: dict, wall_psf: float) -> dict:
    """Read the panel geometry and loads and build the strength combinations.

    wall_psf is the wall self weight; it is needed for the computed seismic pressure.
    """
    lc = num(model.get("lc"), "Unsupported height", 4, 80, default=24)
    hp = num(model.get("parapet"), "Parapet height", 0, 20, default=3)
    P = {"D": num(model.get("PD"), "Roof dead load", 0, 1e5, default=400),
         "Lr": num(model.get("PLr"), "Roof live load", 0, 1e5, default=300),
         "L": num(model.get("PL"), "Floor live load", 0, 1e5, default=0),
         "S": num(model.get("PS"), "Roof snow load", 0, 1e5, default=0)}
    ecc = abs(num(model.get("ecc"), "Eccentricity of the roof load", -48, 48, default=3.0))
    W = abs(num(model.get("wind"), "Wind pressure", -500, 500, default=30))
    sds = num(model.get("SDS"), "SDS", 0, 4, default=1.0)
    Ie = num(model.get("Ie"), "Importance factor Ie", 1, 1.5, default=1.0)
    mode = str(model.get("seismic_mode", "computed"))
    if mode not in ("none", "typed", "computed"):
        raise DesignError("Seismic out-of-plane load must be 'none', 'typed' or 'computed'.")
    coef = None
    if mode == "typed":
        E = abs(num(model.get("seismic"), "Seismic pressure", -1000, 1000, default=0))
    elif mode == "computed":
        coef = max(0.4 * sds * Ie, 0.1)             # ASCE 7-22 12.11.1
        E = coef * wall_psf
    else:
        E = 0.0
    present = {"D"} | {t for t in ("Lr", "L", "S") if P[t] > 0}
    if W > 0:
        present.add("W")
    if E > 0:
        present.add("E")
    # rho = 1.0 for the out-of-plane design of walls (ASCE 7-22 12.3.4.1)
    stg = {"SDS": sds if "E" in present else 0.0, "rho": 1.0, "seismic_factor": "rho",
           "L_companion": 0.5 if model.get("live_half") else 1.0}
    seen, combos = set(), []
    for c in strength_combos(present, stg):
        f = {t: abs(v) if t in ("W", "E") else v for t, v in c["factors"].items()}   # pressure acts either way
        key = tuple(sorted((t, round(v, 6)) for t, v in f.items()))
        if key in seen:
            continue
        seen.add(key)
        combos.append({"name": c["name"].replace("- ", "+ ").lstrip("-"), "ref": "ASCE 7-22 " + c["ref"], "factors": f})
    return {"lc": lc, "hp": hp, "P": P, "ecc": ecc, "W": W, "E": E, "SDS": sds, "Ie": Ie, "seismic_mode": mode,
            "seismic_coef": coef, "wall_psf": wall_psf, "combos": combos, "present": present,
            "parapet_relief": bool(model.get("parapet_relief", False)),
            "live_service": num(model.get("live_service"), "Service live load factor", 0, 1, default=0.5),
            "wind_service": num(model.get("wind_service"), "Service wind factor", 0, 1, default=None) if model.get("wind_service") not in (None, "") else None,
            "seismic_service": num(model.get("seismic_service"), "Service seismic factor", 0, 1, default=0.7)}


def combo_actions(pl: dict, factors: dict, b: float) -> dict:
    """Mid-height actions on a strip b inches wide for one set of load factors.

    Returns Pu (kip), its roof part Puf and wall part Puw, the uniform lateral load w (kip/in),
    the first-order moment Mua (kip-in) and the out-of-plane reactions (plf of wall).
    """
    lc, hp, e = pl["lc"] * 12, pl["hp"] * 12, pl["ecc"]
    k = b / 12 / 1000                                   # plf of wall -> kip on the strip
    Pf_plf = sum(factors.get(t, 0.0) * pl["P"][t] for t in AXIAL_TYPES)
    Pw_plf = factors.get("D", 0.0) * pl["wall_psf"] * (pl["lc"] / 2 + pl["hp"])
    p = factors.get("W", 0.0) * pl["W"] + factors.get("E", 0.0) * pl["E"]        # psf
    w = p * k / 12                                      # kip per inch of height on the strip
    M_lat = w * lc ** 2 / 8
    if pl["parapet_relief"]:
        M_lat -= w * hp ** 2 / 4                        # half the cantilever moment at the roof support
    M_ecc = Pf_plf * k * e / 2
    # reactions per foot of wall, lb/ft: span load, the whole parapet load, and the couple Pf e / lc
    couple = Pf_plf * e / lc
    R_roof = p * pl["lc"] / 2 + p * pl["hp"] * (1 + pl["hp"] / (2 * pl["lc"])) + couple
    R_base = p * pl["lc"] / 2 + couple
    return {"Puf": Pf_plf * k, "Puw": Pw_plf * k, "Pu": (Pf_plf + Pw_plf) * k, "p": p, "w": w,
            "M_lat": M_lat, "M_ecc": M_ecc, "Mua": M_lat + M_ecc, "R_roof": R_roof, "R_base": R_base}


def service_cases(pl: dict, wind_default: float) -> list:
    """Service load sets for the deflection check: D + ψL L + Wa and D + ψL L + 0.7E."""
    kw = pl["wind_service"] if pl["wind_service"] is not None else wind_default
    ke, kl = pl["seismic_service"], pl["live_service"]
    live = {"L": kl} if pl["P"]["L"] > 0 else {}
    ltxt = f" + {kl:g}L" if live else ""
    out = []
    if pl["W"] > 0:
        out.append({"name": f"D{ltxt} + {kw:g}W", "factors": {"D": 1.0, **live, "W": kw}})
    if pl["E"] > 0:
        out.append({"name": f"D{ltxt} + {ke:g}E", "factors": {"D": 1.0, **live, "E": ke}})
    if not out:
        out.append({"name": f"D{ltxt}", "factors": {"D": 1.0, **live}})
    return out


# ------------------------------------------------------------------ ACI 318-19 11.8
def section_at(Pu, As, fy, fc, b, h, d, n):
    """Ase,w, a, c, Icr, Mn and the tension strain for axial load Pu (kip) on the strip."""
    f = fc / 1000
    Ase = As + Pu / fy * h / (2 * d)                    # 11.8.3.1(c)
    a = Ase * fy / (0.85 * f * b)
    c = a / beta1(fc)
    Icr = n * Ase * (d - c) ** 2 + b * c ** 3 / 3
    Mn = Ase * fy * (d - a / 2)
    et = 0.003 * (d - c) / c if c > 0 else 99.0
    ety = fy / ES
    phi = min(0.9, max(0.65, 0.65 + 0.25 * (et - ety) / 0.003))
    return {"Ase": Ase, "a": a, "c": c, "Icr": Icr, "Mn": Mn, "eps_t": et, "phi": phi, "phiMn": phi * Mn}


def magnified(Mua, Pu, lc, Ec, Icr):
    """Eq. 11.8.3.1d. Returns (Mu, magnifier); (inf, inf) when the strip is unstable."""
    den = 1 - 5 * Pu * lc ** 2 / (0.75 * 48 * Ec * Icr)
    if den <= 1e-6:
        return math.inf, math.inf
    return Mua / den, 1 / den


def bilinear_deflection(Ma, Mcr, Mn, d_cr, d_n):
    """Table 11.8.4.1."""
    if Ma <= 2 / 3 * Mcr:
        return Ma / Mcr * d_cr
    if Mn <= 2 / 3 * Mcr:
        return math.inf
    return 2 / 3 * d_cr + (Ma - 2 / 3 * Mcr) / (Mn - 2 / 3 * Mcr) * (d_n - 2 / 3 * d_cr)


def service_deflection(Msa, Ps, Mcr, Mn, d_cr, d_n):
    """Iterate Ma = Msa + Ps Δs (11.8.4.2). Returns (Δs, Ma, iterations, converged)."""
    d = 0.0
    for i in range(1, 201):
        Ma = Msa + Ps * d
        if Ma >= Mn:
            return math.inf, Ma, i, False
        dn = bilinear_deflection(Ma, Mcr, Mn, d_cr, d_n)
        if abs(dn - d) < 1e-7:
            return dn, Msa + Ps * dn, i, True
        d = dn
    return d, Msa + Ps * d, 200, False


def analyze(model: dict) -> dict:
    h = num(model.get("h"), "Wall thickness", 3, 36, default=7.25)
    b = num(model.get("strip"), "Design strip width", 1, 240, default=12)
    fc = num(model.get("fc"), "f'c", 2500, 10000, default=4000)
    fy = num(model.get("fy"), "fy", 40, 100, default=60)
    wc = num(model.get("wc"), "Concrete unit weight", 90, 160, default=150)
    lam = num(model.get("lambda"), "Lightweight factor λ", 0.75, 1.0, default=1.0)
    vs, vdb, vab = bar(model.get("bar_size", "#5"), "Vertical bars")
    s_v = num(model.get("bar_spacing"), "Vertical bar spacing", 2, 48, default=12)
    hs, hdb, hab = bar(model.get("horiz_size", "#4"), "Horizontal bars")
    s_h = num(model.get("horiz_spacing"), "Horizontal bar spacing", 2, 48, default=12)
    layers = str(model.get("layers", "center"))
    if layers not in ("center", "each_face"):
        raise DesignError("Vertical bar layout must be 'center' or 'each_face'.")
    construction = str(model.get("construction", "precast"))
    if construction not in ("precast", "cast"):
        raise DesignError("Construction must be 'precast' (tilt-up) or 'cast' (cast-in-place).")
    cover = num(model.get("cover"), "Clear cover to the vertical bars", 0.5, 6, default=1.0)
    d_default = h / 2 if layers == "center" else h - cover - vdb / 2
    d_in = model.get("d")
    d = num(d_in, "Effective depth d", 0.5, h, default=d_default) if d_in not in (None, "", 0) else d_default
    if d > h - vdb / 2 + 1e-9 or d < 0.25 * h:
        raise DesignError("The effective depth d must lie inside the wall thickness (between h/4 and h less half a bar).")
    nlay = 2 if layers == "each_face" else 1
    As = vab * b / s_v                                   # tension layer on the strip

    wall_psf = wc * h / 12
    pl = panel_loads(model, wall_psf)
    lc = pl["lc"] * 12
    f = fc / 1000
    sq = math.sqrt(fc) / 1000
    Ec = 57 * math.sqrt(fc) if (lam >= 1.0 and wc >= 140) else wc ** 1.5 * 33 * math.sqrt(fc) / 1000
    n = max(6.0, ES / Ec)                                # 11.8.3.1: Es/Ec not less than 6
    Ag = b * h
    Ig = b * h ** 3 / 12
    fr = 7.5 * lam * sq
    Mcr = fr * Ig / (h / 2)
    ety = fy / ES

    rows = []
    for c in pl["combos"]:
        a = combo_actions(pl, c["factors"], b)
        sec = section_at(a["Pu"], As, fy, fc, b, h, d, n)
        Mu, mag = magnified(a["Mua"], a["Pu"], lc, Ec, sec["Icr"])
        ok_m = math.isfinite(Mu)
        rows.append({"name": c["name"], "ref": c["ref"], "Pu": a["Pu"], "Puf": a["Puf"], "Puw": a["Puw"], "p": a["p"],
                     "Mua": a["Mua"] / 12, "M_lat": a["M_lat"] / 12, "M_ecc": a["M_ecc"] / 12,
                     "Ase": sec["Ase"], "a": sec["a"], "c": sec["c"], "Icr": sec["Icr"],
                     "magnifier": mag if ok_m else None, "Mu": Mu / 12 if ok_m else None, "stable": ok_m,
                     "delta_u": (Mu - a["Mua"]) / a["Pu"] if ok_m and a["Pu"] > 0 else None,
                     "phi": sec["phi"], "phiMn": sec["phiMn"] / 12, "eps_t": sec["eps_t"],
                     "dcr": min(99.0, Mu / sec["phiMn"]) if ok_m else 99.0,
                     "stress": a["Pu"] / Ag * 1000, "stress_ratio": a["Pu"] / Ag / (0.06 * f),
                     "R_roof": a["R_roof"], "R_base": a["R_base"]})
    gov = max(rows, key=lambda r: r["dcr"])
    g_ax = max(rows, key=lambda r: r["stress"])
    g_cr = min(rows, key=lambda r: r["phiMn"])
    g_et = min(rows, key=lambda r: r["eps_t"])
    g_rr = max(rows, key=lambda r: r["R_roof"])
    g_rb = max(rows, key=lambda r: r["R_base"])

    checks, lims = [], []
    checks.append(check("Flexure with P-delta, Mu ≤ φMn", gov["Mu"] if gov["stable"] else 99 * gov["phiMn"], gov["phiMn"],
                        "ACI 318-19 11.8.3.1", "k-ft", gov["name"] + ("" if gov["stable"] else ": the strip is unstable (P-delta does not converge)")))
    checks.append(check("Axial stress at mid-height, Pu/Ag ≤ 0.06 f'c", g_ax["stress"], 0.06 * fc, "ACI 318-19 11.8.1.1(d)", "psi", g_ax["name"]))
    lims.append(limit("φMn ≥ Mcr", g_cr["phiMn"], Mcr / 12, "ACI 318-19 11.8.1.1(c)", "k-ft", "min", f"lowest φMn: {g_cr['name']}"))
    lims.append(limit("Tension-controlled, εt ≥ εty + 0.003", g_et["eps_t"] * 1000, (ety + 0.003) * 1000, "ACI 318-19 11.8.1.1(b), 21.2.2", "×10⁻³", "min", g_et["name"]))

    # ---------------- service deflection, 11.8.4
    wind_default = 0.42
    serv = []
    for sc in service_cases(pl, wind_default):
        a = combo_actions(pl, sc["factors"], b)
        sec = section_at(a["Pu"], As, fy, fc, b, h, d, n)
        d_cr = 5 * Mcr * lc ** 2 / (48 * Ec * Ig)
        d_n = 5 * sec["Mn"] * lc ** 2 / (48 * Ec * sec["Icr"])
        ds, Ma, it, conv = service_deflection(a["Mua"], a["Pu"], Mcr, sec["Mn"], d_cr, d_n)
        serv.append({"name": sc["name"], "Ps": a["Pu"], "Msa": a["Mua"] / 12, "Ma": Ma / 12, "Mn": sec["Mn"] / 12, "Icr": sec["Icr"],
                     "delta_cr": d_cr, "delta_n": d_n, "delta_s": ds if conv else None, "converged": conv, "iterations": it,
                     "cracked": Ma > 2 / 3 * Mcr, "limit": lc / 150})
    gs = max(serv, key=lambda r: r["delta_s"] if r["converged"] else math.inf)
    checks.append(check("Service deflection, Δs ≤ lc/150", gs["delta_s"] if gs["converged"] else 99 * lc / 150, lc / 150,
                        "ACI 318-19 11.8.1.1(e), 11.8.4", "in",
                        gs["name"] + (f", Ma = {gs['Ma']:.2f} k-ft " + ("> 2/3 Mcr" if gs["cracked"] else "≤ 2/3 Mcr") if gs["converged"] else ": Ma reaches Mn, no stable deflection")))

    # ---------------- minimum reinforcement and spacing, 11.6 and 11.7
    rho_l = nlay * vab / (s_v * h)
    rho_t = hab * (2 if layers == "each_face" else 1) / (s_h * h)
    if construction == "precast":
        rl_min = rt_min = 0.0010
        txt_l = txt_t = "precast (tilt-up) wall"
    else:
        small_l = vdb <= 0.625 + 1e-9 and fy >= 60
        small_t = hdb <= 0.625 + 1e-9 and fy >= 60
        rl_min = 0.0012 if small_l else 0.0015
        rt_min = 0.0020 if small_t else 0.0025
        txt_l = "cast-in-place, " + ("bars ≤ #5 with fy ≥ 60 ksi" if small_l else "bars > #5 or fy < 60 ksi")
        txt_t = "cast-in-place, " + ("bars ≤ #5 with fy ≥ 60 ksi" if small_t else "bars > #5 or fy < 60 ksi")
    lims.append(limit("Vertical reinforcement ratio ρl", rho_l, rl_min, "ACI 318-19 Table 11.6.1", "", "min", txt_l + ", in-plane Vu ≤ 0.5φVc assumed"))
    lims.append(limit("Horizontal reinforcement ratio ρt", rho_t, rt_min, "ACI 318-19 Table 11.6.1", "", "min", txt_t))
    s_max = min((5 if construction == "precast" else 3) * h, 18.0)
    sref = "11.7.2.2, 11.7.3.2" if construction == "precast" else "11.7.2.1, 11.7.3.1"
    lims.append(limit("Vertical bar spacing", s_v, s_max, f"ACI 318-19 {sref.split(', ')[0]}", "in", "max",
                      ("lesser of 5h and 18 in (exterior wall)" if construction == "precast" else "lesser of 3h and 18 in")))
    lims.append(limit("Horizontal bar spacing", s_h, s_max, f"ACI 318-19 {sref.split(', ')[1]}", "in", "max"))
    if h > 10:
        lims.append(limit("Layers of reinforcement (h > 10 in)", nlay, 2, "ACI 318-19 11.7.2.3", "", "min", "two layers, one near each face"))

    # ---------------- steps for the governing combination
    stp = Steps()
    stp.head("Section and materials")
    stp.add("Wall weight", wall_psf, "psf", f"{wc:g} pcf × {h:g} in / 12")
    stp.add("As (tension layer)", As, "in²", f"{vs} at {s_v:g} in on a {b:g} in strip")
    stp.add("d", d, "in", "h/2, single layer at the centre" if layers == "center" and d == d_default else ("h − cover − db/2" if d == d_default else "entered"))
    stp.add("Ec", Ec, "ksi", "57 000 √f'c" if (lam >= 1.0 and wc >= 140) else "wc^1.5 × 33 √f'c", "ACI 19.2.2.1")
    stp.add("n = Es/Ec", n, "", "not less than 6", "ACI 11.8.3.1")
    stp.add("Mcr", Mcr / 12, "k-ft", f"fr Ig / yt, fr = 7.5λ√f'c = {fr * 1000:.0f} psi, Ig = {Ig:.0f} in⁴", "ACI 24.2.3.5, 19.2.3.1")
    if pl["seismic_mode"] == "computed":
        stp.add("Seismic out-of-plane pressure", pl["E"], "psf", f"max(0.4 SDS Ie, 0.1) × wall weight = {pl['seismic_coef']:.3f} × {wall_psf:.1f}", "ASCE 7-22 12.11.1")
    stp.head(f"Governing combination: {gov['name']}")
    stp.add("Puf (roof load)", gov["Puf"], "kip", "factored roof load on the strip")
    stp.add("Puw (wall above mid-height)", gov["Puw"], "kip", f"factor × {wall_psf:.1f} psf × ({pl['lc']:g}/2 + {pl['hp']:g}) ft")
    stp.add("Pu", gov["Pu"], "kip", "Puf + Puw")
    stp.add("Lateral pressure", gov["p"], "psf", "factored wind and seismic")
    stp.add("Mua", gov["Mua"], "k-ft", f"wu lc²/8 + Puf e/2 = {gov['M_lat']:.3f} + {gov['M_ecc']:.3f}" + (" (parapet relief included)" if pl["parapet_relief"] and pl["hp"] > 0 else ""), "ACI 11.8.3.1")
    stp.add("Ase,w", gov["Ase"], "in²", f"As + (Pu/fy)(h/2d) = {As:.3f} + ({gov['Pu']:.3f}/{fy:g})({h:g}/(2 × {d:.3f}))", "ACI 11.8.3.1(c)")
    stp.add("a", gov["a"], "in", "Ase,w fy / (0.85 f'c lw)")
    stp.add("c", gov["c"], "in", f"a / β1, β1 = {beta1(fc):.2f}", "ACI 22.2.2.4")
    stp.add("Icr", gov["Icr"], "in⁴", "n Ase,w (d − c)² + lw c³/3", "ACI Eq. 11.8.3.1c")
    if gov["stable"]:
        stp.add("Moment magnifier", gov["magnifier"], "", "1 / (1 − 5 Pu lc² / (0.75 × 48 Ec Icr))", "ACI Eq. 11.8.3.1d")
        stp.add("Mu", gov["Mu"], "k-ft", "Mua × magnifier")
        if gov["delta_u"] is not None:
            stp.add("Δu", gov["delta_u"], "in", "5 Mu lc² / (0.75 × 48 Ec Icr)", "ACI Eq. 11.8.3.1b")
    stp.add("εt", gov["eps_t"], "", "0.003 (d − c)/c", "ACI 21.2.2")
    stp.add("φMn", gov["phiMn"], "k-ft", f"φ Ase,w fy (d − a/2), φ = {gov['phi']:.2f}", "ACI 22.2, Table 21.2.2")
    stp.head(f"Service deflection: {gs['name']}")
    stp.add("Ps", gs["Ps"], "kip", "service axial load at mid-height")
    stp.add("Msa (first order)", gs["Msa"], "k-ft", "ws lc²/8 + Psf e/2")
    stp.add("Δcr", gs["delta_cr"], "in", "5 Mcr lc² / (48 Ec Ig)", "ACI Eq. 11.8.4.3a")
    stp.add("Mn (service axial load)", gs["Mn"], "k-ft", "Ase,w fy (d − a/2) with Ps")
    stp.add("Δn", gs["delta_n"], "in", "5 Mn lc² / (48 Ec Icr)", "ACI Eq. 11.8.4.3b")
    if gs["converged"]:
        stp.add("Ma", gs["Ma"], "k-ft", f"Msa + Ps Δs, {gs['iterations']} iterations", "ACI 11.8.4.2")
        stp.add("Δs", gs["delta_s"], "in", "(Ma/Mcr) Δcr" if not gs["cracked"] else "⅔Δcr + (Ma − ⅔Mcr)/(Mn − ⅔Mcr) × (Δn − ⅔Δcr)", "ACI Table 11.8.4.1")
    stp.add("Limit lc/150", lc / 150, "in", "", "ACI 11.8.1.1(e)")
    stp.head("Out-of-plane reactions")
    stp.add("Roof reaction, factored", g_rr["R_roof"], "plf", f"{g_rr['name']}: p lc/2 + p hp (1 + hp/2lc) + Puf e/lc")
    stp.add("Base reaction, factored", g_rb["R_base"], "plf", f"{g_rb['name']}: p lc/2 + Puf e/lc")

    kw = pl["wind_service"] if pl["wind_service"] is not None else wind_default
    notes = [
        "Alternative method for out-of-plane slender wall analysis, ACI 318-19 Section 11.8: simply supported, constant section, maximum moment and deflection at mid-height. Results are for the design strip; the section and loads are taken as uniform along the wall.",
        "The eccentric roof moment and the lateral pressure are taken to bend the wall the same way in every combination, since wind and seismic pressure reverse.",
        ("The parapet pressure reduces the mid-height moment by wu hp²/4 because that option is selected; " if pl["parapet_relief"] and pl["hp"] > 0 else "The relief of the mid-height moment by pressure on the parapet is ignored; ")
        + "the roof reaction includes the full parapet pressure. Parapet pressures from ASCE 7 are usually higher than the wall pressure and are not generated here.",
        f"Seismic load effects use ρ = 1.0 for out-of-plane wall forces (ASCE 7-22 12.3.4.1) with Ev = 0.2 SDS D in the dead load factor. Snow carries the ASCE 7-22 factors (1.0, 0.3, 0.15).",
        f"Service deflection uses D + {pl['live_service']:g}L + {kw:g}W and D + {pl['live_service']:g}L + {pl['seismic_service']:g}E (ASCE 7 Appendix C form referenced by the ACI commentary; the factors can be changed). Mn and Icr for the deflection are computed with the service axial load.",
        "The roof reaction listed is the reaction of this strip model under the strength combinations. The wall anchorage force of ASCE 7-22 12.11.2 is a separate, usually larger, demand: use the wall anchorage tool.",
        "With bars on each face only the layer near the tension face is counted. Minimum reinforcement ratios assume in-plane shear Vu ≤ 0.5φVc.",
        "Not checked: in-plane shear and flexure, out-of-plane shear, concentrated loads and their distribution width (11.8.2.2), openings and the strips beside them, lifting and erection stresses, connections, development and splices, seismic detailing of Chapter 18.",
    ]
    if 0.9 - 0.2 * pl["SDS"] <= 0 and "E" in pl["present"]:
        notes.append("0.9 − 0.2 SDS is not positive: the minimum dead load combination has no net axial compression.")

    allc = checks + lims
    return {
        "ok": all(c["ok"] for c in allc), "dcr": max(c["dcr"] for c in checks), "governing": max(checks, key=lambda c: c["dcr"])["name"],
        "governing_combo": gov["name"], "checks": checks, "limits": lims, "combos": rows, "service": serv,
        "section": {"h": h, "b": b, "d": d, "As": As, "Ag": Ag, "Ig": Ig, "Ec": Ec, "n": n, "fr": fr * 1000, "Mcr": Mcr / 12, "wall_psf": wall_psf,
                    "rho_l": rho_l, "rho_t": rho_t, "layers": layers, "bars": f"{vs} at {s_v:g} in" + (" each face" if nlay == 2 else ""),
                    "horizontal": f"{hs} at {s_h:g} in" + (" each face" if nlay == 2 else ""), "slenderness": lc / h},
        "loads": {"P": pl["P"], "ecc": pl["ecc"], "wind": pl["W"], "seismic": pl["E"], "seismic_coef": pl["seismic_coef"], "seismic_mode": pl["seismic_mode"]},
        "geometry": {"lc": pl["lc"], "parapet": pl["hp"], "h": h},
        "reactions": {"roof": g_rr["R_roof"], "roof_combo": g_rr["name"], "base": g_rb["R_base"], "base_combo": g_rb["name"]},
        "steps": stp.list(), "notes": notes,
    }
