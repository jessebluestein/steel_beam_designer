"""Reinforced concrete masonry wall, out-of-plane, per TMS 402-16 strength design (Section 9.3.5).

Same panel model as the concrete slender wall: a one-foot strip pinned at the base and at the
roof, optional parapet, eccentric roof loads, uniform wind and seismic pressure, design section
at mid-height. Bars sit at the centre of the wall in grouted cells.

For every ASCE 7-22 strength combination: axial stress limit and second-order moment by the
equations of 9.3.5.4.2 (or the moment magnifier of 9.3.5.4.3), φMn with the axial load,
then maximum reinforcement (9.3.3.2) and the service deflection limit 0.007 h (9.3.5.5).

Units: kip, inch, ksi internally. Heights in ft, f'm in psi, roof loads in plf, pressures in psf.
All section values are per foot of wall.
"""
from __future__ import annotations

import math

from .common import DesignError, num, check, limit, Steps
from .slenderwall import ES, bar, panel_loads, combo_actions, service_cases

# Hollow concrete masonry units. Face shell: minimum thickness for the nominal size (ASTM C90).
# Weights in psf of wall for 125 pcf units, ungrouted and fully grouted (ASCE 7 Table C3.1-1);
# partial grouting is interpolated on the grouted share of the cells.
CMU = {
    6: {"tfs": 1.00, "hollow_psf": 30.0, "grouted_psf": 62.0},
    8: {"tfs": 1.25, "hollow_psf": 39.0, "grouted_psf": 83.0},
    10: {"tfs": 1.25, "hollow_psf": 47.0, "grouted_psf": 105.0},
    12: {"tfs": 1.25, "hollow_psf": 54.0, "grouted_psf": 126.0},
}
CELL = 8.0          # cell spacing, and the width of wall made solid by one grouted cell, in
# Modulus of rupture normal to the bed joints, psi (TMS 402-16 Table 9.1.9.2):
# (hollow units ungrouted, hollow units fully grouted)
FR = {
    "PCL_MS": (84.0, 163.0),     # portland cement-lime or mortar cement, Type M or S
    "PCL_N": (64.0, 158.0),      # portland cement-lime or mortar cement, Type N
    "MC_MS": (51.0, 153.0),      # masonry cement or air-entrained PCL, Type M or S
    "MC_N": (31.0, 145.0),       # masonry cement or air-entrained PCL, Type N
}
MORTAR_NAMES = {"PCL_MS": "Type M or S portland cement-lime", "PCL_N": "Type N portland cement-lime",
                "MC_MS": "Type M or S masonry cement", "MC_N": "Type N masonry cement"}
EMU = 0.0025        # maximum usable masonry strain, concrete masonry (9.3.2)
PHI = 0.9           # 9.1.4.4


class _Zone:
    """Compression zone per foot of wall: width bf over the face shell, then bw."""

    def __init__(self, bf, bw, tfs):
        self.bf, self.bw, self.tfs = bf, bw, tfs

    def area(self, x):
        return self.bf * min(x, self.tfs) + self.bw * max(0.0, x - self.tfs)

    def depth(self, A):
        """Depth of the zone that gives area A."""
        A1 = self.bf * self.tfs
        return A / self.bf if A <= A1 else self.tfs + (A - A1) / self.bw

    def centroid(self, x):
        t1, t2 = min(x, self.tfs), max(0.0, x - self.tfs)
        A = self.area(x)
        return (self.bf * t1 * t1 / 2 + self.bw * t2 * (self.tfs + t2 / 2)) / A if A > 0 else 0.0

    def inertia_about_na(self, c):
        """Second moment of the compression zone about the neutral axis at depth c."""
        return self.bf * c ** 3 / 3 - (self.bf - self.bw) * max(0.0, c - self.tfs) ** 3 / 3


def cracked(P, As, fy, fm, n, t, d, zone):
    """c (Eq. 9-31 with a flanged zone where needed) and Icr (Eq. 9-30) for axial load P, kip per ft."""
    c = zone.depth((As * fy + P) / (0.64 * fm))
    Icr = n * (As + P / fy * t / (2 * d)) * (d - c) ** 2 + zone.inertia_about_na(c)
    return c, Icr


def nominal(P, As, fy, fm, d, zone):
    """Mn for bars at depth d with the axial load P/φ acting at mid-thickness (d = t/2 here)."""
    C = As * fy + P / PHI
    a = zone.depth(C / (0.80 * fm))
    return C * (d - zone.centroid(a)), a


def second_order(M0, P, h, Em, In, Icr, Mcr):
    """Converged Mu = M0 + P δu with δu from Eqs. 9-25/9-26. Returns (Mu, δu, cracked) or (inf, inf, True)."""
    k = 5 * h ** 2 / (48 * Em)
    den = 1 - P * k / In
    if den > 1e-9 and M0 / den < Mcr:
        Mu = M0 / den
        return Mu, k * Mu / In, False
    den = 1 - P * k / Icr
    if den <= 1e-9:
        return math.inf, math.inf, True
    Mu = (M0 + P * k * Mcr * (1 / In - 1 / Icr)) / den
    return Mu, k * (Mcr / In + (Mu - Mcr) / Icr), True


def magnifier(M0, P, h, Em, In, Icr, Mcr):
    """Section 9.3.5.4.3: Mu = ψ Mu0, ψ = 1/(1 − Pu/Pe), Pe = π² Em Ieff / h²."""
    for Ieff, crk in ((0.75 * In, False), (Icr, True)):
        Pe = math.pi ** 2 * Em * Ieff / h ** 2
        if P < Pe * (1 - 1e-9):
            Mu = M0 / (1 - P / Pe)
            if crk or Mu < Mcr:
                return Mu, (Mu - M0) / P if P > 0 else 0.0, crk
    return math.inf, math.inf, True


def analyze(model: dict) -> dict:
    tn = int(num(model.get("t_nominal"), "Nominal thickness", 6, 12, default=8))
    if tn not in CMU:
        raise DesignError("Nominal CMU thickness must be 6, 8, 10 or 12 in.")
    grouting = str(model.get("grouting", "full"))
    if grouting not in ("full", "partial"):
        raise DesignError("Grouting must be 'full' or 'partial'.")
    fm_psi = num(model.get("fm"), "f'm", 1000, 4000, default=2000)
    fy = num(model.get("fy"), "fy", 40, 80, default=60)
    mortar = str(model.get("mortar", "PCL_MS"))
    if mortar not in FR:
        raise DesignError("Unknown mortar type.")
    bs, bdb, bab = bar(model.get("bar_size", "#5"), "Vertical bars")
    s = num(model.get("bar_spacing"), "Vertical bar spacing", 8, 96, default=16)
    if abs(s / CELL - round(s / CELL)) > 1e-6:
        raise DesignError("Vertical bar spacing must be a multiple of 8 in (the cell spacing).")
    method = str(model.get("method", "second_order"))
    if method not in ("second_order", "magnifier"):
        raise DesignError("Method must be 'second_order' (9.3.5.4.2) or 'magnifier' (9.3.5.4.3).")
    row = CMU[tn]
    t, tfs = tn - 0.375, row["tfs"]
    g = 1.0 if grouting == "full" else min(1.0, CELL / s)            # share of the wall length that is solid
    core = t - 2 * tfs
    An = 12 * (2 * tfs + g * core)
    In = t ** 3 - (1 - g) * core ** 3                                  # 12 in strip: 12 t³/12
    Sn = In / (t / 2)
    psf_table = row["hollow_psf"] + g * (row["grouted_psf"] - row["hollow_psf"])
    w_in = model.get("wall_psf")
    wall_psf = num(w_in, "Wall weight", 10, 300) if w_in not in (None, "", 0) else psf_table
    fm = fm_psi / 1000
    Em = 900 * fm
    n = ES / Em
    fr_u, fr_g = FR[mortar]
    fr = (fr_u + g * (fr_g - fr_u)) / 1000
    Mcr = fr * Sn
    d = t / 2
    As = bab * 12 / s
    # compression width per foot: bar spacing limited to 6 t and 72 in (5.1.2), web = grouted cells
    beff = min(s, 6 * tn, 72.0)
    bf = 12.0 if grouting == "full" else 12 * beff / s
    bw = 12.0 if grouting == "full" else min(bf, 12 * CELL / s)
    zone = _Zone(bf, bw, tfs if grouting == "partial" else t)

    pl = panel_loads(model, wall_psf)
    h = pl["lc"] * 12
    ht = h / tn
    f_lim = (0.05 if ht > 30 else 0.20) * fm_psi
    solve = second_order if method == "second_order" else magnifier

    rows = []
    for cmb in pl["combos"]:
        a = combo_actions(pl, cmb["factors"], 12.0)
        c, Icr = cracked(a["Pu"], As, fy, fm, n, t, d, zone)
        Icr = min(Icr, In)
        Mu, du, crk = solve(a["Mua"], a["Pu"], h, Em, In, Icr, Mcr)
        Mn, ab = nominal(a["Pu"], As, fy, fm, d, zone)
        stable = math.isfinite(Mu)
        rows.append({"name": cmb["name"], "ref": cmb["ref"], "Pu": a["Pu"], "Puf": a["Puf"], "Puw": a["Puw"], "p": a["p"],
                     "Mu0": a["Mua"] / 12, "M_lat": a["M_lat"] / 12, "M_ecc": a["M_ecc"] / 12, "c": c, "Icr": Icr, "a": ab,
                     "Mu": Mu / 12 if stable else None, "delta_u": du if stable else None, "cracked": crk, "stable": stable,
                     "phiMn": PHI * Mn / 12, "dcr": min(99.0, Mu / (PHI * Mn)) if stable and Mn > 0 else 99.0,
                     "stress": a["Pu"] / An * 1000, "stress_ratio": a["Pu"] / An * 1000 / f_lim,
                     "R_roof": a["R_roof"], "R_base": a["R_base"]})
    gov = max(rows, key=lambda r: r["dcr"])
    g_ax = max(rows, key=lambda r: r["stress"])
    g_rr = max(rows, key=lambda r: r["R_roof"])
    g_rb = max(rows, key=lambda r: r["R_base"])
    mref = "TMS 402-16 9.3.5.4.2" if method == "second_order" else "TMS 402-16 9.3.5.4.3"

    checks, lims = [], []
    checks.append(check("Flexure with second-order moment, Mu ≤ φMn", gov["Mu"] if gov["stable"] else 99 * gov["phiMn"], gov["phiMn"],
                        mref + ", 9.3.5.2", "k-ft/ft", gov["name"] + ("" if gov["stable"] else ": the wall is unstable (second-order moment does not converge)")))
    checks.append(check("Axial stress at mid-height, Pu/An", g_ax["stress"], f_lim, "TMS 402-16 9.3.5.4.2", "psi",
                        f"{g_ax['name']}; limit {'0.05' if ht > 30 else '0.20'} f'm, h/t = {ht:.1f}"))

    # ---------------- service deflection, 9.3.5.5
    serv = []
    for sc in service_cases(pl, 0.6):
        a = combo_actions(pl, sc["factors"], 12.0)
        c, Icr = cracked(a["Pu"], As, fy, fm, n, t, d, zone)
        Icr = min(Icr, In)
        Ms, ds, crk = second_order(a["Mua"], a["Pu"], h, Em, In, Icr, Mcr)
        ok_s = math.isfinite(Ms)
        serv.append({"name": sc["name"], "Ps": a["Pu"], "Ms0": a["Mua"] / 12, "Mser": Ms / 12 if ok_s else None, "Icr": Icr,
                     "delta_s": ds if ok_s else None, "cracked": crk, "converged": ok_s, "limit": 0.007 * h})
    gs = max(serv, key=lambda r: r["delta_s"] if r["converged"] else math.inf)
    checks.append(check("Service deflection, δs ≤ 0.007 h", gs["delta_s"] if gs["converged"] else 99 * 0.007 * h, 0.007 * h, "TMS 402-16 9.3.5.5", "in",
                        gs["name"] + (f", Mser = {gs['Mser']:.2f} k-ft " + ("≥ Mcr" if gs["cracked"] else "< Mcr") if gs["converged"] else ": no stable deflection")))

    # ---------------- maximum reinforcement, 9.3.3.2
    ety = fy / ES
    c_max = d * EMU / (EMU + 1.5 * ety)
    P_max = combo_actions(pl, {"D": 1.0, "L": 0.75}, 12.0)["Pu"]       # D + 0.75L + 0.525QE; QE has no axial part
    As_max = (0.80 * fm * zone.area(0.80 * c_max) - P_max) / fy
    lims.append(limit("Maximum reinforcement, As ≤ As,max", As, max(As_max, 0.0), "TMS 402-16 9.3.3.2", "in²/ft", "max",
                      f"steel strain 1.5 εy at εmu = 0.0025, P = D + 0.75L = {P_max:.2f} kip/ft"))
    lims.append(limit("Bar diameter ≤ nominal thickness / 8", bdb, tn / 8, "TMS 402-16 9.3.3.1", "in", "max"))
    lims.append(limit("Bar size ≤ #9", bdb, 1.128, "TMS 402-16 9.3.3.1", "in", "max"))
    if grouting == "partial" and s > beff:
        lims.append(limit("Bar spacing within the effective compression width", s, beff, "TMS 402-16 5.1.2", "in", "max",
                          "informative: the compression width per bar is limited to the lesser of 6 t and 72 in and has been reduced"))
        lims[-1]["ok"] = True

    stp = Steps()
    stp.head("Section per foot of wall")
    stp.add("Actual thickness t", t, "in", f"{tn} in nominal − 3/8 in")
    stp.add("Solid share of the wall", g, "", "fully grouted" if g >= 1 else f"8 in grouted cell every {s:g} in")
    stp.add("Wall weight", wall_psf, "psf", (f"{row['hollow_psf']:g} + {g:.3f} × ({row['grouted_psf']:g} − {row['hollow_psf']:g}), 125 pcf units" if wall_psf == psf_table else "entered"), "ASCE 7 Table C3.1-1")
    stp.add("An", An, "in²", f"12 [2 × {tfs:g} + {g:.3f} × {core:.3f}]")
    stp.add("In", In, "in⁴", f"{t:g}³ − (1 − {g:.3f}) × {core:.3f}³")
    stp.add("Sn", Sn, "in³", "In / (t/2)")
    stp.add("Em", Em, "ksi", "900 f'm", "TMS 402-16 4.2.2")
    stp.add("n = Es/Em", n, "")
    stp.add("fr", fr * 1000, "psi", f"{MORTAR_NAMES[mortar]}: {fr_u:g} ungrouted, {fr_g:g} fully grouted" + (", interpolated" if 0 < g < 1 else ""), "TMS 402-16 Table 9.1.9.2")
    stp.add("Mcr", Mcr / 12, "k-ft", "fr Sn")
    stp.add("As", As, "in²/ft", f"{bs} at {s:g} in, d = t/2 = {d:.3f} in")
    if grouting == "partial":
        stp.add("Compression width per foot: flange / web", f"{bf:.2f} / {bw:.2f}", "in", f"flange 12 × min(s, 6t, 72)/s over the {tfs:g} in face shell, web 12 × 8/s", "TMS 402-16 5.1.2")
    if pl["seismic_mode"] == "computed":
        stp.add("Seismic out-of-plane pressure", pl["E"], "psf", f"max(0.4 SDS Ie, 0.1) × wall weight = {pl['seismic_coef']:.3f} × {wall_psf:.1f}", "ASCE 7-22 12.11.1")
    stp.head(f"Governing combination: {gov['name']}")
    stp.add("Puf (roof load)", gov["Puf"], "kip/ft")
    stp.add("Puw (wall above mid-height)", gov["Puw"], "kip/ft", f"factor × {wall_psf:.1f} psf × ({pl['lc']:g}/2 + {pl['hp']:g}) ft")
    stp.add("Pu / An", gov["stress"], "psi", f"limit {f_lim:.0f} psi", "TMS 402-16 9.3.5.4.2")
    stp.add("First-order moment", gov["Mu0"], "k-ft", f"wu h²/8 + Puf eu/2 = {gov['M_lat']:.3f} + {gov['M_ecc']:.3f}", "TMS Eq. 9-23")
    stp.add("c", gov["c"], "in", "(As fy + Pu) / (0.64 f'm b)", "TMS Eq. 9-31")
    stp.add("Icr", gov["Icr"], "in⁴", "n (As + Pu/fy × t/2d)(d − c)² + b c³/3", "TMS Eq. 9-30")
    if gov["stable"]:
        stp.add("Mu", gov["Mu"], "k-ft", ("wu h²/8 + Puf eu/2 + Pu δu, converged" if method == "second_order" else "ψ Mu,0, ψ = 1/(1 − Pu/Pe)") + (", cracked" if gov["cracked"] else ", uncracked"), mref)
        stp.add("δu", gov["delta_u"], "in", "5 Mcr h²/(48 Em In) + 5 (Mu − Mcr) h²/(48 Em Icr)" if gov["cracked"] and method == "second_order" else ("5 Mu h²/(48 Em In)" if method == "second_order" else "(Mu − Mu,0)/Pu"), "TMS Eqs. 9-25, 9-26")
    stp.add("a", gov["a"], "in", "(As fy + Pu/φ) / (0.80 f'm b)")
    stp.add("φMn", gov["phiMn"], "k-ft", "φ (As fy + Pu/φ)(d − a/2), φ = 0.9", "TMS 402-16 9.3.5.2, 9.1.4.4")
    stp.head(f"Service deflection: {gs['name']}")
    stp.add("Ps", gs["Ps"], "kip/ft")
    stp.add("First-order service moment", gs["Ms0"], "k-ft")
    if gs["converged"]:
        stp.add("Mser", gs["Mser"], "k-ft", "with P δs, converged")
        stp.add("δs", gs["delta_s"], "in", "Eq. 9-25 or 9-26 with Mser", "TMS 402-16 9.3.5.5")
    stp.add("Limit 0.007 h", 0.007 * h, "in", "", "TMS 402-16 9.3.5.5")
    stp.head("Out-of-plane reactions")
    stp.add("Roof reaction, factored", g_rr["R_roof"], "plf", f"{g_rr['name']}: p h/2 + p hp (1 + hp/2h) + Puf e/h")
    stp.add("Base reaction, factored", g_rb["R_base"], "plf", f"{g_rb['name']}: p h/2 + Puf e/h")

    kw = pl["wind_service"] if pl["wind_service"] is not None else 0.6
    notes = [
        "Strength design of a reinforced masonry wall for out-of-plane loads, TMS 402-16 Section 9.3.5: simply supported strip, uniform lateral load, bars at the centre of the wall, design section at mid-height. Values are per foot of wall.",
        ("Second-order moments use the equations of 9.3.5.4.2 with the bilinear deflection (Mcr with In, then Icr); the converged value is solved directly." if method == "second_order"
         else "Second-order moments use the moment magnifier of 9.3.5.4.3 with Ieff = 0.75 In below Mcr and Icr above."),
        f"Section properties are computed from the face shell thickness ({tfs:g} in) with each grouted cell making 8 in of wall solid; webs of ungrouted cells are ignored. The axial stress uses the net area, which is conservative against the gross area named in the code.",
        f"Wall weight comes from a built-in table for 125 pcf units ({row['hollow_psf']:g} psf ungrouted, {row['grouted_psf']:g} psf fully grouted) unless a weight is entered. Check it against the units specified.",
        "Mcr = fr Sn without the benefit of axial compression. The nominal strength takes the axial load as Pu/φ at mid-thickness.",
        "The eccentric roof moment and the lateral pressure are taken to bend the wall the same way. The relief from pressure on the parapet is "
        + ("included in the mid-height moment." if pl["parapet_relief"] and pl["hp"] > 0 else "ignored for the mid-height moment.") + " The roof reaction includes the full parapet pressure.",
        f"Service deflection uses D + {pl['live_service']:g}L + {kw:g}W and D + {pl['live_service']:g}L + {pl['seismic_service']:g}E (allowable-stress level lateral loads; the factors can be changed).",
        "Seismic load effects use ρ = 1.0 for out-of-plane wall forces (ASCE 7-22 12.3.4.1). The roof reaction is the reaction of this strip model; the wall anchorage force of ASCE 7-22 12.11.2 is a separate demand.",
        "Not checked: in-plane shear and flexure, out-of-plane shear, concentrated loads and bearing, openings, prescriptive seismic reinforcement (TMS 402 Chapter 7), horizontal reinforcement, development and splices, and the parapet as a cantilever.",
    ]
    allc = checks + lims
    return {
        "ok": all(c["ok"] for c in allc), "dcr": max(c["dcr"] for c in checks), "governing": max(checks, key=lambda c: c["dcr"])["name"],
        "governing_combo": gov["name"], "checks": checks, "limits": lims, "combos": rows, "service": serv, "method": method,
        "section": {"t_nominal": tn, "t": t, "tfs": tfs, "grouting": grouting, "solid_share": g, "An": An, "In": In, "Sn": Sn, "Em": Em, "n": n,
                    "fr": fr * 1000, "Mcr": Mcr / 12, "d": d, "As": As, "wall_psf": wall_psf, "bars": f"{bs} at {s:g} in", "spacing": s,
                    "bf": bf, "bw": bw, "h_over_t": ht, "stress_limit": f_lim, "As_max": As_max},
        "loads": {"P": pl["P"], "ecc": pl["ecc"], "wind": pl["W"], "seismic": pl["E"], "seismic_coef": pl["seismic_coef"], "seismic_mode": pl["seismic_mode"]},
        "geometry": {"lc": pl["lc"], "parapet": pl["hp"], "h": t},
        "reactions": {"roof": g_rr["R_roof"], "roof_combo": g_rr["name"], "base": g_rb["R_base"], "base_combo": g_rb["name"]},
        "steps": stp.list(), "notes": notes,
    }
