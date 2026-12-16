"""Reinforced concrete masonry shear wall, in-plane, per TMS 402-16 strength design (Chapter 9, 7.3.2).

Same load model as the concrete shear wall: one wall pier fixed at the base, lateral forces (W, E)
and gravity loads (D, L, Lr, S) at a list of levels, ASCE 7-22 strength combinations, design at the
base section.

Checks: flexure with axial load by strain compatibility (εmu = 0.0025, 0.80 f'm over 0.80c, φ = 0.9,
compression bars neglected), axial strength with the h/r reduction (9.3.4.1.1), in-plane shear
(9.3.4.1.2) with γg for partial grouting, the capacity design shear rule for special walls
(7.3.2.6.1.1), maximum reinforcement (9.3.3.2) and the prescriptive seismic reinforcement of 7.3.2.

Units: kip, inch, ksi internally. Lengths in ft, f'm in psi, moments reported in kip-ft.
"""
from __future__ import annotations

import math

from .common import DesignError, num, check, limit, Steps
from .slenderwall import ES, bar
from .masonrywall import CMU, CELL, EMU, PHI
from .concreteshearwall import read_levels, base_actions, wall_combos, clip_curve, moment_at, c_values

PHI_V = 0.80                      # 9.1.4.5
END = CELL / 2                    # distance from the wall end to the centre of the first cell, in
ALPHA = {"ordinary": 1.5, "intermediate": 3.0, "special": 4.0}     # tension strain multiple of εy, 9.3.3.2
TYPE_NAMES = {"ordinary": "Ordinary reinforced", "intermediate": "Intermediate reinforced", "special": "Special reinforced"}
DEFAULT_LEVELS = [
    {"h": 10, "W": 8, "E": 14, "D": 30, "L": 12, "Lr": 0, "S": 0},
    {"h": 20, "W": 6, "E": 22, "D": 22, "L": 0, "Lr": 8, "S": 0},
]


def bar_layout(lw, s, A_web, n_end, A_end):
    """End bars in the n_end cells at each end (4 in, 12 in, ... from the end); web bars at equal
    spacing not more than s between the innermost end bars. Returns [(x, area, kind)]."""
    xe = END + CELL * (n_end - 1)
    out = []
    for i in range(n_end):
        out += [(END + CELL * i, A_end, "end"), (lw - END - CELL * i, A_end, "end")]
    Li = lw - 2 * xe
    spaces = max(1, int(math.ceil(Li / s - 1e-9)))
    out += [(xe + Li * k / spaces, A_web, "web") for k in range(1, spaces)]
    return sorted(out), Li / spaces


def grouted_segments(lw, xs):
    """Lengths of wall made solid by a grouted cell at each bar, merged: [(x1, x2)]."""
    segs = []
    for x in sorted(xs):
        a, b = max(0.0, x - CELL / 2), min(lw, x + CELL / 2)
        if segs and a <= segs[-1][1] + 1e-9:
            segs[-1] = (segs[-1][0], max(segs[-1][1], b))
        else:
            segs.append((a, b))
    return segs


class Section:
    """Wall section lw long: face shells everywhere plus solid grouted lengths; bars [(x, area)]."""

    def __init__(self, lw, t, tfs, fm_psi, fy, bars, segs):
        self.lw, self.t, self.tfs, self.fm, self.fy, self.bars = lw, t, tfs, fm_psi / 1000, fy, bars
        self.core = t - 2 * tfs
        self.segs = segs                                   # [(0, lw)] when fully grouted
        self.Lg = sum(b - a for a, b in segs)
        self.An = 2 * tfs * lw + self.core * self.Lg
        self.In = lw * t ** 3 / 12 - (lw - self.Lg) * self.core ** 3 / 12      # out of plane
        self.r = math.sqrt(self.In / self.An)
        self.Ast = sum(a for _, a in bars)
        self.dt = max(x for x, _ in bars)

    def block(self, a):
        """Compression force (kip) and its moment about mid-length (kip-in) for a stress block of depth a."""
        a = min(a, self.lw)
        s = 0.80 * self.fm
        C = s * 2 * self.tfs * a
        M = C * (self.lw / 2 - a / 2)
        for x1, x2 in self.segs:
            x2 = min(x2, a)
            if x2 > x1:
                F = s * self.core * (x2 - x1)
                C += F
                M += F * (self.lw / 2 - (x1 + x2) / 2)
        return C, M

    def point(self, c, fy_factor=1.0, comp_steel=False):
        """Nominal Pn and Mn (about mid-length) for neutral axis depth c from the compression end."""
        fy = self.fy * fy_factor
        C, M = self.block(0.80 * c)
        T = Cs = 0.0
        for x, A in self.bars:
            e = EMU * (x - c) / c                          # tension +
            if e > 0:
                F = A * min(fy, ES * e)
                T += F
                M += F * (x - self.lw / 2)
            elif comp_steel:
                F = A * min(fy, ES * -e)
                Cs += F
                M += F * (self.lw / 2 - x)
        return {"c": c, "C": C, "Cs": Cs, "T": T, "Pn": C + Cs - T, "Mn": M, "eps_t": EMU * (self.dt - c) / c}

    def at_axial(self, P, fy_factor=1.0):
        lo, hi = 1e-4 * self.lw, 20.0 * self.lw
        if self.point(lo, fy_factor)["Pn"] >= P:
            return self.point(lo, fy_factor)
        if self.point(hi, fy_factor)["Pn"] <= P:
            return self.point(hi, fy_factor)
        for _ in range(80):
            mid = 0.5 * (lo + hi)
            if self.point(mid, fy_factor)["Pn"] < P:
                lo = mid
            else:
                hi = mid
        return self.point(0.5 * (lo + hi), fy_factor)

    def axial_strength(self, h):
        """Pn of 9.3.4.1.1 with the bars neglected (not laterally tied) and the slenderness factor."""
        sl = h / self.r
        R = 1 - (sl / 140) ** 2 if sl <= 99 else (70 / sl) ** 2
        return 0.80 * 0.80 * self.fm * self.An * R, sl, R

    def curves(self, cap):
        pts = [self.point(c) for c in c_values(self.lw)]
        nominal = [(0.0, -self.Ast * self.fy)] + [(p["Mn"], p["Pn"]) for p in pts]
        design = [(PHI * m, PHI * p) for m, p in nominal]
        return nominal, clip_curve(design, cap)


def shear_limit_coef(r):
    """Upper limit on Vn/(Anv √f'm γg): 6 for Mu/(Vu dv) ≤ 0.25, 4 for ≥ 1.0, linear between (9.3.4.1.2)."""
    return 6.0 if r <= 0.25 else 4.0 if r >= 1.0 else 6.0 - 2.0 * (r - 0.25) / 0.75


def analyze(model: dict) -> dict:
    lw_ft = num(model.get("lw"), "Wall length lw", 2, 200, default=16)
    tn = int(num(model.get("t_nominal"), "Nominal thickness", 8, 12, default=8))
    if tn not in (8, 10, 12):
        raise DesignError("Nominal CMU thickness must be 8, 10 or 12 in.")
    grouting = str(model.get("grouting", "full"))
    if grouting not in ("full", "partial"):
        raise DesignError("Grouting must be 'full' or 'partial'.")
    wtype = str(model.get("wall_type", "special"))
    if wtype not in ALPHA:
        raise DesignError("Wall type must be 'ordinary', 'intermediate' or 'special'.")
    fm_psi = num(model.get("fm"), "f'm", 1500, 4000, default=2000)
    fy = num(model.get("fy"), "fy", 40, 80, default=60)
    vs, vdb, vab = bar(model.get("v_size", "#5"), "Vertical bars")
    es, edb, eab = bar(model.get("end_size", "#5"), "End bars")
    hs, hdb, hab = bar(model.get("h_size", "#5"), "Horizontal bars")
    s_v = num(model.get("v_spacing"), "Vertical bar spacing", 8, 120, default=32)
    s_h = num(model.get("h_spacing"), "Horizontal bar spacing", 8, 120, default=32)
    for sp, nm in ((s_v, "Vertical"), (s_h, "Horizontal")):
        if abs(sp / CELL - round(sp / CELL)) > 1e-6:
            raise DesignError(f"{nm} bar spacing must be a multiple of 8 in (the block module).")
    n_end = int(num(model.get("end_count"), "End bars at each end", 1, 12, default=2))
    n_h = int(num(model.get("h_count"), "Horizontal bars per bond beam", 1, 2, default=1))

    lw = lw_ft * 12
    if 2 * (END + CELL * (n_end - 1)) > lw - CELL:
        raise DesignError("The end bars do not fit in this wall length.")
    row = CMU[tn]
    t, tfs = tn - 0.375, row["tfs"]
    levels, hw_ft = read_levels(model, DEFAULT_LEVELS)
    hw = hw_ft * 12
    hu_in = model.get("hu")
    hu_ft = num(hu_in, "Unsupported height", 1, 200) if hu_in not in (None, "", 0) else levels[0]["h"]
    hu = hu_ft * 12

    layout, s_act = bar_layout(lw, s_v, vab, n_end, eab)
    xs = [x for x, _, _ in layout]
    segs = [(0.0, lw)] if grouting == "full" else grouted_segments(lw, xs)
    sec = Section(lw, t, tfs, fm_psi, fy, [(x, a) for x, a, _ in layout], segs)
    g = sec.Lg / lw
    psf_table = row["hollow_psf"] + g * (row["grouted_psf"] - row["hollow_psf"])
    w_in = model.get("wall_psf")
    wall_psf = num(w_in, "Wall weight", 10, 300) if w_in not in (None, "", 0) else psf_table
    sw = wall_psf * lw_ft * hw_ft / 1000 if model.get("self_weight", True) else 0.0
    act = base_actions(levels, sw)
    rows, stg = wall_combos(act, model)

    fm = fm_psi / 1000
    rf = math.sqrt(fm_psi)
    Anv, dv = sec.An, lw
    gamma = 1.0 if grouting == "full" else 0.75
    Av = n_h * hab
    Vns = 0.5 * Av / s_h * fy * dv
    Pn_ax, slender, Rs = sec.axial_strength(hu)
    Pmax = PHI * Pn_ax
    nominal, design = sec.curves(Pmax)
    special = wtype == "special"

    for r in rows:
        Pu, Mu, Vu = r["Pu"], r["Mu"] * 12, r["Vu"]
        phiMn = moment_at(design, Pu) if Pu <= Pmax else None
        r["phiMn"] = (phiMn or 0.0) / 12
        r["flex_dcr"] = min(99.0, Mu / phiMn) if phiMn and phiMn > 0 else (0.0 if Mu == 0 and phiMn is not None else 99.0)
        mv = min(1.0, Mu / (Vu * dv)) if Vu > 0 else 1.0
        r["MVd"] = Mu / (Vu * dv) if Vu > 0 else None
        Vnm = max(0.0, (4.0 - 1.75 * mv) * Anv * rf / 1000 + 0.25 * Pu)
        Vlim = shear_limit_coef(mv) * Anv * rf / 1000 * gamma
        Vn = min((Vnm + Vns) * gamma, Vlim)
        r.update(Vnm=Vnm, Vns=Vns, Vn_limit=Vlim, Vn=Vn, phiVn=PHI_V * Vn, limited=(Vnm + Vns) * gamma > Vlim,
                 shear_dcr=Vu / (PHI_V * Vn) if Vn > 0 else (99.0 if Vu > 0 else 0.0))
        r["Vcap"], r["cap_dcr"], r["Mn"] = None, 0.0, None
        if special and r["seismic"] and Vu > 0 and Mu > 0:
            Mn = sec.at_axial(Pu)["Mn"]
            V125 = 1.25 * Mn / Mu * Vu
            Vreq = min(V125, PHI_V * 2.5 * Vu)             # Vn need not exceed 2.5 Vu
            r.update(Mn=Mn / 12, V125=V125, Vcap=Vreq, cap_dcr=Vreq / (PHI_V * Vn) if Vn > 0 else 99.0)

    g_v = max(rows, key=lambda r: r["shear_dcr"])
    g_m = max(rows, key=lambda r: r["flex_dcr"])
    g_p = max(rows, key=lambda r: r["Pu"])
    checks = [
        check("In-plane shear", g_v["Vu"], g_v["phiVn"], "TMS 402-16 9.3.4.1.2", "kip",
              f"{g_v['name']}; γg = {gamma:g}" + ("; Vn at the upper limit" if g_v["limited"] else ""), "φ (Vnm + Vns) γg, φ = 0.80"),
        check("Flexure with axial load", g_m["Mu"], g_m["phiMn"], "TMS 402-16 9.3.2, 9.3.4.1.1", "k-ft",
              f"{g_m['name']}; Pu = {g_m['Pu']:.1f} kip", "φMn at Pu, strain compatibility, φ = 0.9"),
        check("Axial compression", max(g_p["Pu"], 0.0), Pmax, "TMS 402-16 9.3.4.1.1", "kip",
              f"{g_p['name']}; h/r = {slender:.1f}", "φ 0.80 (0.80 f'm An) × slenderness factor"),
    ]
    g_c = None
    if special and any(r["Vcap"] is not None for r in rows):
        g_c = max(rows, key=lambda r: r["cap_dcr"])
        checks.append(check("Shear at 1.25 Mn (special wall)", g_c["Vcap"], g_c["phiVn"], "TMS 402-16 7.3.2.6.1.1", "kip",
                            f"{g_c['name']}; 1.25 Mn/Mu × Vu = {g_c['V125']:.1f} kip, 2.5 Vu = {2.5 * g_c['Vu']:.1f} kip",
                            "φVn ≥ shear at 1.25 Mn; Vn need not exceed 2.5 Vu"))

    # maximum reinforcement, 9.3.3.2
    lat = [act["M"][k] * 12 / (abs(act["V"][k]) * dv) for k in ("W", "E") if abs(act["V"][k]) > 0]
    mvd = max(lat) if lat else None
    alpha = ALPHA[wtype] if (mvd is None or mvd >= 1.0) else 1.5
    ey = fy / ES
    c_max = EMU / (EMU + alpha * ey) * sec.dt
    pm = sec.point(c_max, comp_steel=True)
    P_allow = pm["Pn"]
    P_max_reinf = act["P"]["D"] + 0.75 * act["P"]["L"]
    lims = [limit("Axial load for maximum reinforcement", P_max_reinf, P_allow, "TMS 402-16 9.3.3.2", "kip", "max",
                  f"D + 0.75L + 0.525QE; steel strain {alpha:g} εy at the far bar, c = {c_max:.1f} in")]

    # bar size and prescriptive seismic reinforcement
    Ag = lw * t
    rho_v = sec.Ast / Ag
    rho_h = Av / (s_h * t)
    s_v_max_actual = max([b - a for a, b in zip(xs, xs[1:])] or [0.0])
    lims.append(limit("Bar diameter", max(vdb, edb, hdb), min(tn / 8, 1.128), "TMS 402-16 9.3.3.1", "in", "max", "No. 9 and one-eighth of the nominal wall thickness"))
    if special:
        smax = min(lw / 3, hw / 3, 48.0)
        lims += [
            limit("Vertical steel ratio", 100 * rho_v, 0.07, "TMS 402-16 7.3.2.6(c)", "%", "min", "gross area lw × t"),
            limit("Horizontal steel ratio", 100 * rho_h, 0.07, "TMS 402-16 7.3.2.6(c)", "%", "min"),
            limit("Sum of the steel ratios", 100 * (rho_v + rho_h), 0.20, "TMS 402-16 7.3.2.6(c)", "%", "min"),
            limit("Vertical bar spacing", s_v_max_actual, smax, "TMS 402-16 7.3.2.6(a)", "in", "max", "lw/3, hw/3, 48 in"),
            limit("Horizontal bar spacing", s_h, smax, "TMS 402-16 7.3.2.6(b)", "in", "max", "lw/3, hw/3, 48 in"),
            limit("Vertical steel area", sec.Ast, Av / s_h * hw / 3, "TMS 402-16 7.3.2.6(c)", "in²", "min", "at least one-third of the shear reinforcement"),
        ]
    elif wtype == "intermediate":
        lims.append(limit("Vertical bar spacing", s_v_max_actual, 48.0, "TMS 402-16 7.3.2.5", "in", "max"))
        lims.append(limit("Horizontal bar spacing", s_h, 120.0, "TMS 402-16 7.3.2.3.1", "in", "max", "bond beam bars of at least 0.2 in²"))
    else:
        lims.append(limit("Vertical bar spacing", s_v_max_actual, 120.0, "TMS 402-16 7.3.2.3.1", "in", "max", "bars of at least 0.2 in²"))
        lims.append(limit("Horizontal bar spacing", s_h, 120.0, "TMS 402-16 7.3.2.3.1", "in", "max", "bond beam bars of at least 0.2 in²"))

    # ------------------------------------------------------------------ steps
    stp = Steps()
    stp.head("Base actions (unfactored)")
    for k, nm in (("W", "wind"), ("E", "seismic")):
        if k in stg["present"]:
            stp.add(f"V {nm}", act["V"][k], "kip", "Σ F at the levels")
            stp.add(f"M {nm}", act["M"][k], "k-ft", "Σ F × height")
    stp.add("Wall self weight", sw, "kip", f"{wall_psf:.1f} psf × {lw_ft:g} × {hw_ft:g} ft" if sw else "not included")
    stp.add("P dead", act["P"]["D"], "kip", "Σ D + self weight")
    for k in ("L", "Lr", "S"):
        if act["P"][k] > 0:
            stp.add(f"P {k}", act["P"][k], "kip", "Σ at the levels")
    stp.head("Section")
    stp.add("t", t, "in", f"{tn} in nominal unit, face shell {tfs:g} in")
    stp.add("Grouted length", sec.Lg, "in", "whole wall" if grouting == "full" else f"8 in at each of {len(xs)} bars, overlaps merged")
    stp.add("An = Anv", sec.An, "in²", f"2 × {tfs:g} × {lw:g} + {sec.core:g} × {sec.Lg:g}")
    stp.add("r (out of plane)", sec.r, "in", "√(In/An)")
    stp.add("h/r", slender, "", f"h = {hu_ft:g} ft")
    stp.add("Ast, all vertical bars", sec.Ast, "in²", f"{2 * n_end} {es} end bars + {len(xs) - 2 * n_end} {vs} at {s_act:.1f} in")
    stp.head(f"Shear: {g_v['name']}")
    stp.add("Vu", g_v["Vu"], "kip")
    stp.add("Mu/(Vu dv)", g_v["MVd"] if g_v["MVd"] is not None else 0.0, "", f"dv = lw = {dv:g} in; not taken above 1.0 in Vnm")
    stp.add("Vnm", g_v["Vnm"], "kip", f"[4.0 − 1.75 Mu/(Vu dv)] Anv √f'm + 0.25 Pu, Pu = {g_v['Pu']:.1f} kip", "TMS Eq. 9-20")
    stp.add("Vns", Vns, "kip", f"0.5 (Av/s) fy dv = 0.5 × {Av:g}/{s_h:g} × {fy:g} × {dv:g}", "TMS Eq. 9-21")
    stp.add("Upper limit on Vn", g_v["Vn_limit"], "kip", f"{shear_limit_coef(min(1.0, g_v['MVd'] or 1.0)):.2f} Anv √f'm γg", "TMS Eq. 9-18, 9-19")
    stp.add("Vn", g_v["Vn"], "kip", f"(Vnm + Vns) γg, γg = {gamma:g}", "TMS Eq. 9-17")
    stp.add("φVn", g_v["phiVn"], "kip", "φ = 0.80", "TMS 9.1.4.5")
    if g_c:
        stp.head(f"Capacity design shear: {g_c['name']}")
        stp.add("Mn at Pu", g_c["Mn"], "k-ft", f"Pu = {g_c['Pu']:.1f} kip")
        stp.add("Shear at 1.25 Mn", g_c["V125"], "kip", "1.25 Mn / Mu × Vu", "TMS 7.3.2.6.1.1")
        stp.add("Required φVn", g_c["Vcap"], "kip", "not more than φ × 2.5 Vu")
    stp.head(f"Flexure and axial: {g_m['name']}")
    pt = sec.at_axial(g_m["Pu"] / PHI)
    stp.add("Pu", g_m["Pu"], "kip")
    stp.add("Mu", g_m["Mu"], "k-ft")
    stp.add("c at Pn = Pu/φ", pt["c"], "in", "εmu = 0.0025, stress block 0.80 f'm over 0.80c", "TMS 9.3.2")
    stp.add("Masonry compression C", pt["C"], "kip")
    stp.add("Steel tension T", pt["T"], "kip", "Σ As min(fy, Es εs), bars in compression neglected")
    stp.add("φMn at Pu", g_m["phiMn"], "k-ft", "φ = 0.9, from the design interaction curve", "TMS 9.1.4.4")
    stp.add("Pn", Pn_ax, "kip", f"0.80 [0.80 f'm An] × {Rs:.3f}; factor " + ("1 − (h/140r)²" if slender <= 99 else "(70r/h)²"), "TMS Eq. 9-15, 9-16")
    stp.head("Maximum reinforcement")
    stp.add("Mu/(Vu dv)", mvd if mvd is not None else 0.0, "", "largest for the lateral load types")
    stp.add("Tension strain factor", alpha, "", f"{TYPE_NAMES[wtype].lower()} wall" + ("" if mvd is None or mvd >= 1 else ", Mu/(Vu dv) < 1"), "TMS 9.3.3.2")
    stp.add("c", c_max, "in", f"εmu/(εmu + {alpha:g} εy) × d, d = {sec.dt:g} in")
    stp.add("C masonry + C steel − T", P_allow, "kip", f"{pm['C']:.1f} + {pm['Cs']:.1f} − {pm['T']:.1f}")
    stp.add("P = D + 0.75L + 0.525QE", P_max_reinf, "kip", "axial load from QE is zero in this model")

    notes = [
        "One wall pier, fixed at the base and designed at the base section, running bond. Lateral forces and gravity loads at the levels are summed by load type and combined with the ASCE 7-22 strength combinations; lateral load is taken in either direction.",
        f"End bars sit in the {n_end} cell(s) at each end (first bar 4 in from the end, then 8 in on centre). Web bars are spread at equal spacing of {s_act:.1f} in, not more than the spacing entered, between the innermost end bars. Lay the bars out on the 8 in module in the field.",
        "Flexure uses strain compatibility with εmu = 0.0025 and a stress block of 0.80 f'm over 0.80c. Bars in compression are neglected because they are not laterally tied (9.3.2); the maximum reinforcement check counts them, as 9.3.3.2 allows.",
        ("Fully grouted: the whole thickness is effective." if grouting == "full" else
         "Partially grouted: only the cells with vertical bars are grouted. The compression zone is the two face shells plus the grouted cells; webs of ungrouted cells and grouted bond beams are ignored. γg = 0.75 applies to shear."),
        f"Net shear area Anv is the net section An. The axial strength uses the out-of-plane radius of gyration and the unsupported height of {hu_ft:g} ft.",
        f"Seismic effects use ρ = {stg['rho']:g} and Ev = 0.2 SDS D in the dead load factor (SDS = {stg['SDS']:g}). Enter E as the unfactored horizontal seismic force QE.",
        "Maximum reinforcement may instead be satisfied with special boundary elements designed by 9.3.6.5; that route is not covered.",
        "Not checked: overturning, sliding and the foundation; out-of-plane bending (see the masonry wall module); openings and coupling; flanges; development, splices and hooks of the shear reinforcement (9.3.3.3, 7.3.2.6); shear friction at the base (not required by TMS 402-16); drift.",
    ]
    if special:
        notes.append("Special reinforced wall: shear reinforcement must be uniformly distributed and anchored around the end vertical bars with standard hooks (7.3.2.6). The capacity design rule is applied to seismic combinations, with Mn computed at the combination axial load.")

    allc = checks + lims
    gov = max(checks, key=lambda c: c["dcr"])
    k = 1 / 12
    return {
        "ok": all(c["ok"] for c in allc), "dcr": gov["dcr"], "governing": gov["name"],
        "governing_combo": {"shear": g_v["name"], "flexure": g_m["name"], "axial": g_p["name"]},
        "checks": checks, "limits": lims, "combos": rows,
        "section": {"lw": lw_ft, "t": t, "t_nominal": tn, "hw": hw_ft, "hu": hu_ft, "ratio": hw / lw, "An": sec.An, "Lg": sec.Lg, "r": sec.r,
                    "slenderness": slender, "slender_factor": Rs, "Ast": sec.Ast, "rho_v": rho_v, "rho_h": rho_h, "gamma_g": gamma,
                    "phiPn_max": Pmax, "wall_psf": wall_psf, "grouting": grouting, "wall_type": wtype, "Vns": Vns,
                    "vertical": f"{vs} at {s_act:.1f} in", "horizontal": f"{n_h} {hs} at {s_h:g} in", "end": f"{n_end} {es} each end",
                    "h_spacing": s_h, "alpha": alpha, "c_max": c_max},
        "bars": [{"x": x, "As": a, "kind": kd} for x, a, kd in layout],
        "levels": levels, "base": act,
        "curve": {"design": [[m * k, p] for m, p in design] + [[0.0, Pmax]], "nominal": [[m * k, p] for m, p in nominal]},
        "steps": stp.list(), "notes": notes,
    }
