"""Flitch beam: steel plate(s) bolted between or alongside wood plies, simple span, ASD.

Wood per the NDS (2018/2024), steel plate per AISC 360-22 (ASD), ASCE 7-22 Section 2.4 combinations.

Method
  The wood and the steel are bolted together and deflect together, so each carries load in
  proportion to its flexural stiffness: wood E'·Iw, steel 29000·Is (both centred on the same axis).
  Under sustained (dead) load the wood creeps and sheds load to the plate: for dead load the wood
  stiffness is divided by the creep factor Kcr (NDS 3.5.2). Each material is checked with the larger
  of its two shares: wood with the short-term share of everything, steel with the long-term share
  of dead load plus the short-term share of the rest.
  Loads are assumed to be delivered to the wood. The bolts move the plate's share into the plate
  along the span and, unless the plate bears on the support, back into the wood at each end.
  Bolt values: NDS yield limit equations (woodledger.yield_limit), wood loaded perpendicular to grain.

Units: lb, in, psi internally. Span in ft, uniform loads in plf, point loads in lb.

model = {
  "name": "FB-1", "span": 14,
  "kind": "sawn", "grade": "DF-L No.2", "b": 1.5, "d": 11.25, "plies": 2,   # or "member": catalog name
  "n_plates": 1, "tp": 0.5, "dp": 11.0, "Fy": 36,
  "dist_loads": [{"type": "D", "w": 200}, {"type": "L", "w": 400}],
  "point_loads": [{"type": "L", "P": 2000, "x": 7}],
  "self_weight": true, "lu": 0,                    # unbraced length of the compression edge, ft (0 = continuous)
  "bolt_dia": 0.5, "bolt_spacing": 16, "bolts_per_station": 2, "bolt_edge": 2.0, "end_bolts": 4,
  "plate_bears": true, "bearing": 3.5, "defl_limit_LL": 360, "defl_limit_TL": 240, "kcr": 1.5, "G": 0.50
}
"""
from __future__ import annotations

import math

import numpy as np

from . import wood, woodcolumn
from .combos import service_combos, transient_combos
from .common import E as E_STEEL_KSI, DesignError, num, check, limit, summarize, Steps, frac
from .woodledger import FYB_BOLT, dowel_bearing, yield_limit

ES = E_STEEL_KSI * 1000.0      # psi
STEEL_PCF = 490.0
OMEGA_B = 1.67                 # AISC 360-22 F1
OMEGA_V = 1.67                 # AISC 360-22 G1
FU = {36: 58000.0, 50: 65000.0}                     # psi: A36, A572 Gr. 50
KINDS = ("sawn", "timber", "lvl", "psl")
TYPES = ("D", "L", "Lr", "S")
# AISC 360-22 Table J3.4 minimum edge distance, standard holes (in)
MIN_EDGE = {0.5: 0.75, 0.625: 0.875, 0.75: 1.0, 0.875: 1.125, 1.0: 1.25}


# ------------------------------------------------------------------ simple span
def span_actions(L, xs, w=0.0, points=(), tri=0.0):
    """Simple span of length L. Uniform load w, point loads [(P, a)], and a symmetric triangular load
    with peak tri at midspan. Returns (M, EI·y, R_left, R_right) with M and EI·y as arrays at xs.
    Any consistent units; downward loads give positive M and y."""
    xs = np.asarray(xs, dtype=float)
    M = w * xs * (L - xs) / 2
    y = w * xs * (L ** 3 - 2 * L * xs ** 2 + xs ** 3) / 24
    Rl = Rr = w * L / 2
    for P, a in points:
        b = L - a
        left = xs <= a
        M = M + np.where(left, P * b * xs / L, P * a * (L - xs) / L)
        y = y + np.where(left, P * b * xs * (L ** 2 - b ** 2 - xs ** 2) / (6 * L),
                         P * a * (L - xs) * (L ** 2 - a ** 2 - (L - xs) ** 2) / (6 * L))
        Rl, Rr = Rl + P * b / L, Rr + P * a / L
    if tri:
        xm = np.minimum(xs, L - xs)                       # symmetric
        M = M + tri * L * xm / 4 - tri * xm ** 3 / (3 * L)
        y = y + tri * xm * (5 * L ** 2 - 4 * xm ** 2) ** 2 / (960 * L)
        Rl, Rr = Rl + tri * L / 4, Rr + tri * L / 4
    return M, y, Rl, Rr


def grid(L, points=(), n=240):
    xs = set(np.linspace(0.0, L, n + 1).tolist())
    xs.update(a for _, a in points)
    return np.array(sorted(xs))


# ------------------------------------------------------------------ parts
def plate_flexure(t, d, Fy, Lb):
    """Nominal strength (lb-in) of one rectangular plate bent about its strong axis, AISC 360-22 F11,
    Cb = 1.0, capped at first yield My so the plate stays elastic (consistent with stiffness sharing).
    Fy in psi. Returns dict(Mn, My, Mp, ratio, state)."""
    S, Z = t * d ** 2 / 6, t * d ** 2 / 4
    My, Mp = Fy * S, Fy * Z
    r = Lb * d / t ** 2
    if r <= 0.08 * ES / Fy:
        Mltb, state = Mp, "yielding"                                  # F11.1
    elif r <= 1.9 * ES / Fy:
        Mltb, state = min((1.52 - 0.274 * r * Fy / ES) * My, Mp), "inelastic lateral-torsional buckling"   # F11-2
    else:
        Mltb, state = min(1.9 * ES / r * S, Mp), "elastic lateral-torsional buckling"                      # F11-3, F11-4
    if Mltb >= My:
        return {"Mn": My, "My": My, "Mp": Mp, "ratio": r, "state": "first yield", "Mltb": Mltb}
    return {"Mn": Mltb, "My": My, "Mp": Mp, "ratio": r, "state": state, "Mltb": Mltb}


def bolt_value(D, G, t_ply, n_plies, tp, n_plates, Fu):
    """Reference Z⊥ (lb) of one bolt through all the layers, wood loaded perpendicular to grain.
    Layers alternate wood / steel. Two layers: single shear; three: double shear; more: the lowest
    single-shear plane value times the number of planes (NDS 12.3.9), with members that have a
    shear plane on both faces counted at half thickness."""
    if n_plates == n_plies - 1:
        layers = ["w" if i % 2 == 0 else "s" for i in range(n_plies + n_plates)]
    elif n_plates == n_plies + 1:
        layers = ["s" if i % 2 == 0 else "w" for i in range(n_plies + n_plates)]
    elif n_plates == n_plies:
        layers = ["w" if i % 2 == 0 else "s" for i in range(n_plies + n_plates)]
    else:
        raise DesignError("Plates must alternate with the wood plies: use one fewer, the same number, or one more plate than plies.")
    Few = dowel_bearing(G, D, 90.0)
    Fes = 1.5 * Fu                                        # NDS 12.3.3 / Table 12G footnote: 87,000 psi for A36
    planes = len(layers) - 1
    if planes == 1:
        y = yield_limit(D, FYB_BOLT, t_ply, tp, Few, Fes, theta=90.0)
        desc = "single shear"
    elif planes == 2:
        if layers[1] == "s":      # steel main member, wood side members
            y = yield_limit(D, FYB_BOLT, tp, t_ply, Fes, Few, theta=90.0, double=True)
            desc = "double shear, steel main member"
        else:
            y = yield_limit(D, FYB_BOLT, t_ply, tp, Few, Fes, theta=90.0, double=True)
            desc = "double shear, steel side plates"
    else:
        best = None
        for i in range(planes):
            a, b = i, i + 1
            th = []
            for j in (a, b):
                full = t_ply if layers[j] == "w" else tp
                th.append(full if j in (0, len(layers) - 1) else full / 2)
            (tw, ts) = (th[0], th[1]) if layers[a] == "w" else (th[1], th[0])
            yi = yield_limit(D, FYB_BOLT, tw, ts, Few, Fes, theta=90.0)
            if best is None or yi["Z"] < best["Z"]:
                best = yi
        y = dict(best, Z=best["Z"] * planes)
        desc = f"{planes} shear planes, lowest single-shear plane × {planes}"
    return {"Z": y["Z"], "mode": y["mode"], "planes": planes, "desc": desc, "Fe_wood": Few, "Fe_steel": Fes,
            "layers": "".join(layers)}


def _member(m):
    if m.get("member") and not m.get("custom"):
        mem = wood.member_from_spec({"name": m["member"]})
    else:
        mem = wood.member_from_spec({"custom": True, "kind": m.get("kind") or "sawn", "grade": m.get("grade") or ("DF-L No.2" if (m.get("kind") or "sawn") == "sawn" else None),
                                     "b": m.get("b") if m.get("b") not in (None, "") else 1.5,
                                     "d": m.get("d") if m.get("d") not in (None, "") else 11.25,
                                     "plies": m.get("plies") if m.get("plies") not in (None, "") else 2})
    if mem["kind"] not in KINDS:
        raise DesignError("Flitch beams here use sawn lumber, timber, LVL or PSL plies.")
    return mem


def _loads(m, L):
    """Per load type: uniform w (lb/in) and point loads [(P lb, a in)]."""
    out = {t: {"w": 0.0, "points": []} for t in TYPES}
    for i, d in enumerate(m.get("dist_loads") or []):
        t = d.get("type") or "D"
        if t not in TYPES:
            raise DesignError(f"Uniform load {i + 1}: load type must be D, L, Lr or S.")
        out[t]["w"] += num(d.get("w"), f"Uniform load {i + 1}", 0, 1e6, default=0) / 12
    for i, p in enumerate(m.get("point_loads") or []):
        t = p.get("type") or "D"
        if t not in TYPES:
            raise DesignError(f"Point load {i + 1}: load type must be D, L, Lr or S.")
        P = num(p.get("P"), f"Point load {i + 1}", 0, 1e7, default=0)
        a = num(p.get("x"), f"Point load {i + 1} position", 0, L / 12, default=L / 24) * 12
        if P > 0:
            out[t]["points"].append((P, a))
    return out


def analyze(model: dict) -> dict:
    m = model or {}
    steps = Steps()
    L_ft = num(m.get("span"), "Span", 2, 60, default=14)
    L = L_ft * 12
    mem = _member(m)
    ref, d, bw, n = mem["ref"], mem["d"], mem["b"], mem["plies"]
    t_ply = bw / n
    npl = int(num(m.get("n_plates"), "Number of plates", 1, 5, default=1))
    tp = num(m.get("tp"), "Plate thickness", 0.1875, 2, default=0.5)
    dp = num(m.get("dp"), "Plate depth", 2, 72, default=max(2.0, d - 0.25))
    Fy_ksi = num(m.get("Fy"), "Plate Fy", 36, 50, default=36)
    if Fy_ksi not in (36, 50):
        raise DesignError("Plate Fy must be 36 or 50 ksi.")
    Fy, Fu = Fy_ksi * 1000.0, FU[int(Fy_ksi)]
    if dp > d + 1e-6:
        raise DesignError("The plate must not be deeper than the wood plies.")
    G = num(m.get("G"), "Specific gravity", 0.3, 0.75, default=0.50)
    Db = num(m.get("bolt_dia"), "Bolt diameter", 0.5, 1.0, default=0.5)
    if Db not in MIN_EDGE:
        raise DesignError("Bolt diameter must be 1/2, 5/8, 3/4, 7/8 or 1 in.")
    s_b = num(m.get("bolt_spacing"), "Bolt spacing", 2, 96, default=16)
    n_st = int(num(m.get("bolts_per_station"), "Bolts at each station", 1, 4, default=2))
    e_b = num(m.get("bolt_edge"), "Bolt edge distance", 0.5, d / 2, default=min(2.0, d / 2))
    n_end = int(num(m.get("end_bolts"), "End bolts", 0, 40, default=4))
    plate_bears = bool(m.get("plate_bears", True))
    brg = num(m.get("bearing"), "Bearing length", 0.5, 24, default=3.5)
    lu = num(m.get("lu"), "Unbraced length", 0, L_ft, default=0) * 12
    lim_LL = num(m.get("defl_limit_LL"), "Live deflection limit", 60, 2000, default=360)
    lim_TL = num(m.get("defl_limit_TL"), "Total deflection limit", 60, 2000, default=240)
    kcr = num(m.get("kcr"), "Creep factor Kcr", 1.0, 3.0, default=1.5)

    # ---- section and stiffness
    Aw, Sw, Iw = bw * d, bw * d ** 2 / 6, bw * d ** 3 / 12
    As, Ss, Is = npl * tp * dp, npl * tp * dp ** 2 / 6, npl * tp * dp ** 3 / 12
    Ew = ref["E"]
    EIw, EIs = Ew * Iw, ES * Is
    EI, EI_lt = EIw + EIs, EIw / kcr + EIs
    kw, ks, ks_lt = EIw / EI, EIs / EI, EIs / EI_lt
    plf_w, plf_s = mem["plf"], STEEL_PCF * As / 144
    steps.head("Section and load sharing")
    steps.add(f"Wood: {mem['name']}", f"{frac(bw)} × {frac(d)}", "in", expr=f"Iw = {Iw:.1f} in⁴, Sw = {Sw:.1f} in³")
    steps.add(f"Steel: ({npl}) PL {frac(tp)} × {frac(dp)}, Fy {Fy_ksi:g} ksi", f"{frac(npl * tp)} × {frac(dp)}", "in",
              expr=f"Is = {Is:.1f} in⁴, Ss = {Ss:.2f} in³")
    steps.add("E'·Iw (wood)", EIw / 1e6, "10⁶ lb-in²", expr=f"{Ew:.0f} × {Iw:.1f}", ref="NDS 3.5.1")
    steps.add("Es·Is (steel)", EIs / 1e6, "10⁶ lb-in²", expr=f"29,000,000 × {Is:.1f}")
    steps.add("Steel share, short term ks = EsIs/ΣEI", ks, "", expr=f"wood share {kw:.3f}")
    steps.add(f"Steel share of dead load, long term (wood E'/Kcr, Kcr = {kcr:g})", ks_lt, "", ref="NDS 3.5.2")
    steps.add("Equivalent all-wood width of the plates n·t = (Es/E')·Σt", ES / Ew * npl * tp, "in", expr=f"n = {ES / Ew:.1f}")

    # ---- actions by load type
    ld = _loads(m, L)
    if bool(m.get("self_weight", True)):
        ld["D"]["w"] += (plf_w + plf_s) / 12
    present = {t for t in TYPES if ld[t]["w"] > 0 or ld[t]["points"]}
    if not present - ({"D"} if not (m.get("dist_loads") or m.get("point_loads")) else set()):
        raise DesignError("No loads on the beam.")
    allpts = [p for t in TYPES for p in ld[t]["points"]]
    xs = grid(L, allpts)
    act = {t: span_actions(L, xs, ld[t]["w"], ld[t]["points"]) for t in present}
    combos = service_combos(present, {}, gravity_wind_only=True)

    def comb(f, i, share=None):
        """Combined action i (0 M, 1 EIy, 2 Rl, 3 Rr); share maps a load type to a multiplier."""
        return sum(fac * (share(t) if share else 1.0) * act[t][i] for t, fac in f.items())

    # ---- adjustment factors
    kind = mem["kind"]
    CF = (12 / d) ** ref["size_exp"] if kind in ("lvl", "psl") else mem.get("CF", 1.0)
    plate = plate_flexure(tp, dp, Fy, s_b)
    Ma_s = npl * plate["Mn"] / OMEGA_B
    Va_s = 0.6 * Fy * As / OMEGA_V
    bolt = bolt_value(Db, G, t_ply, n, tp, npl, Fu)
    Fcp = ref["Fc_perp"]

    worst = {}

    def keep(key, ratio, **kw_):
        if key not in worst or ratio > worst[key]["ratio"]:
            worst[key] = dict(kw_, ratio=ratio)

    rows = []
    for c in combos:
        f = c["factors"]
        cd = max(wood.CD.get(t, 1.0) for t, fac in f.items() if fac != 0)
        steel_share = lambda t: ks_lt if t == "D" else ks                     # noqa: E731
        M = comb(f, 0)
        Mmax = float(M.max())
        V = float(max(comb(f, 2), comb(f, 3)))
        Ms = float(comb(f, 0, steel_share).max())
        Vs = float(max(comb(f, 2, steel_share), comb(f, 3, steel_share)))
        ws = sum(fac * steel_share(t) * ld[t]["w"] for t, fac in f.items()) * 12       # plf into the plate
        Mw, Vw = kw * Mmax, (V if not plate_bears else kw * V)
        Fb_star = ref["Fb"] * cd * CF
        CL, RB, _ = woodcolumn.beam_stability(Fb_star, ref["Emin"], lu, d, bw)
        if RB > 50:
            raise DesignError("Wood slenderness RB > 50 (NDS 3.3.3.7): brace the compression edge.")
        Fbp, Fvp = Fb_star * CL, ref["Fv"] * cd
        fb, fv = Mw / Sw, 1.5 * Vw / Aw
        Zp = bolt["Z"] * cd
        keep("wood_b", fb / Fbp, fb=fb, Fbp=Fbp, M=Mw, combo=c["name"], CD=cd, CL=CL)
        keep("wood_v", fv / Fvp, fv=fv, Fvp=Fvp, V=Vw, combo=c["name"], CD=cd)
        keep("steel_b", Ms / Ma_s, M=Ms, combo=c["name"])
        keep("steel_v", Vs / Va_s, V=Vs, combo=c["name"])
        keep("bolt_w", ws / Zp, w=ws, Zp=Zp, combo=c["name"], CD=cd)
        keep("bolt_end", Vs / Zp, R=Vs, Zp=Zp, combo=c["name"], CD=cd, Fvp=Fvp)
        keep("bearing", V, R=V, combo=c["name"])
        pts = [(fac * steel_share(t) * P, a) for t, fac in f.items() for P, a in ld[t]["points"]]
        for P, a in pts:
            keep("bolt_pt", P / Zp, P=P, x=a / 12, Zp=Zp, combo=c["name"], CD=cd)
        rows.append({"combo": c["name"], "CD": cd, "M": Mmax / 12, "V": V, "M_wood": Mw / 12, "M_steel": Ms / 12})

    wb, wv, sb, sv = worst["wood_b"], worst["wood_v"], worst["steel_b"], worst["steel_v"]
    steps.head("Wood plies (NDS)")
    steps.add(f"Wood moment ({wb['combo']})", wb["M"] / 12, "lb-ft", expr=f"short-term share {kw:.3f} of the beam moment")
    steps.add("fb = Mw/Sw", wb["fb"], "psi")
    steps.add("F'b = Fb·CD·CF·CL", wb["Fbp"], "psi", expr=f"{ref['Fb']} × {wb['CD']:g} × {CF:.3f} × {wb['CL']:.3f}", ref="NDS Table 4.3.1")
    steps.add(f"Wood shear ({wv['combo']})", wv["V"], "lb",
              expr="share of the end shear (plate bears on the support)" if plate_bears else "full end shear: the plate does not bear on the support")
    steps.add("fv = 1.5·V/A", wv["fv"], "psi", expr=f"F'v = Fv·CD = {wv['Fvp']:.0f} psi", ref="NDS 3.4.2")
    steps.head("Steel plate (AISC 360-22, ASD)")
    steps.add(f"Plate moment ({sb['combo']})", sb["M"] / 12, "lb-ft", expr="long-term share of D + short-term share of the rest")
    steps.add("Lb·d/t² with Lb = bolt spacing", plate["ratio"], "", expr=f"0.08E/Fy = {0.08 * ES / Fy:.0f}, 1.9E/Fy = {1.9 * ES / Fy:.0f}",
              ref="AISC 360-22 F11.2")
    steps.add("Mn per plate", plate["Mn"] / 12, "lb-ft", expr=f"{plate['state']}; My = Fy·S = {plate['My'] / 12:.0f} lb-ft", ref="AISC 360-22 F11")
    steps.add("Mn/Ω, all plates", Ma_s / 12, "lb-ft", expr=f"Ω = {OMEGA_B}", ref="AISC 360-22 F1")
    steps.add("Vn/Ω = 0.6·Fy·A/Ω", Va_s, "lb", expr=f"Ω = {OMEGA_V}", ref="AISC 360-22 G4")

    # ---- deflection
    yD = act["D"][1] if "D" in present else np.zeros(len(xs))
    trans = transient_combos(present, {})
    d_live, live_name = 0.0, ""
    y_live = np.zeros(len(xs))
    for c in trans:
        y = comb(c["factors"], 1) / EI
        if float(y.max()) > d_live:
            d_live, live_name, y_live = float(y.max()), c["name"], y
    d_dead_st = float((yD / EI).max())
    d_dead_lt = float((yD / EI_lt).max())
    d_total = float((yD / EI_lt + y_live).max())
    steps.head("Deflection")
    steps.add("ΣEI short term", EI / 1e6, "10⁶ lb-in²")
    steps.add("ΣEI long term (wood E'/Kcr)", EI_lt / 1e6, "10⁶ lb-in²", ref="NDS 3.5.2")
    steps.add("Dead load deflection, immediate / long term", f"{d_dead_st:.3f} / {d_dead_lt:.3f}", "in")
    if trans:
        steps.add(f"Live deflection ({live_name})", d_live, "in", expr=f"limit L/{lim_LL:g} = {L / lim_LL:.3f} in")
    steps.add("Total long-term deflection", d_total, "in", expr=f"limit L/{lim_TL:g} = {L / lim_TL:.3f} in")

    # ---- bolts
    bw_, be, bg = worst["bolt_w"], worst["bolt_end"], worst["bearing"]
    steps.head("Bolts (NDS yield limit equations)")
    steps.add("Fe⊥ = 6100·G^1.45/√D (wood)", bolt["Fe_wood"], "psi", ref="NDS Table 12.3.3")
    steps.add("Fe steel = 1.5·Fu", bolt["Fe_steel"], "psi", ref="NDS 12.3.3")
    steps.add(f"Z⊥ per bolt ({bolt['desc']})", bolt["Z"], "lb", expr=f"yield mode {bolt['mode']}, Kθ = 1.25", ref="NDS Table 12.3.1A")
    s_req = None
    checks = [
        check(f"Wood bending ({wb['combo']})", wb["fb"], wb["Fbp"], ref="NDS 3.3", unit="psi", note=f"CD = {wb['CD']:g}, wood share {kw:.2f}"),
        check(f"Wood shear ({wv['combo']})", wv["fv"], wv["Fvp"], ref="NDS 3.4.2", unit="psi",
              note="share of the end shear" if plate_bears else "full end shear"),
        check(f"Steel plate bending ({sb['combo']})", sb["M"] / 12, Ma_s / 12, ref="AISC 360-22 F11", unit="lb-ft",
              note=f"{plate['state']}, Mn/Ω; steel share {ks:.2f} ({ks_lt:.2f} of dead, long term)"),
        check(f"Steel plate shear ({sv['combo']})", sv["V"], Va_s, ref="AISC 360-22 G4", unit="lb"),
    ]
    if trans:
        checks.append(check(f"Live deflection (L/{lim_LL:g})", d_live, L / lim_LL, ref="IBC Table 1604.3", unit="in", note=live_name))
    checks.append(check(f"Total deflection with creep (L/{lim_TL:g})", d_total, L / lim_TL, ref="IBC Table 1604.3, NDS 3.5.2", unit="in"))
    if bw_["w"] > 0:
        s_req = n_st * bw_["Zp"] / bw_["w"] * 12
        steps.add(f"Load to move into the plate ({bw_['combo']})", bw_["w"], "plf", expr=f"Z' = Z·CD = {bw_['Zp']:.0f} lb per bolt")
        steps.add("Required bolt spacing = n·Z'/w", s_req, "in", expr=f"{n_st} bolt(s) at each station")
        checks.append(check("Bolt spacing along the span", s_b, s_req, ref="NDS 12.3, Table 12.3.1A", unit="in",
                            note=f"{n_st} × {frac(Db)} in bolt(s) at {s_b:g} in, Z' = {bw_['Zp']:.0f} lb each ({bw_['combo']})"))
    pt = worst.get("bolt_pt")
    pt_bolts = None
    if pt:
        pt_bolts = math.ceil(pt["P"] / pt["Zp"] - 1e-9)
        steps.add(f"Largest point load share to the plate ({pt['combo']})", pt["P"], "lb",
                  expr=f"{pt_bolts} extra bolt(s) grouped at x = {pt['x']:.2f} ft")
    Vr = None
    if not plate_bears:
        steps.add(f"Plate end reaction ({be['combo']})", be["R"], "lb", expr="returned to the wood by the end bolts")
        checks.append(check("End bolts (plate reaction to the wood)", be["R"], n_end * be["Zp"], ref="NDS 12.3, Table 12.3.1A", unit="lb",
                            note=f"{n_end} bolts at each end, Z' = {be['Zp']:.0f} lb each"))
        de = d - e_b                                   # loaded edge is the bottom; unloaded edge to the nearest bolt = e_b
        Vr = 2.0 / 3.0 * be["Fvp"] * bw * de * (de / d) ** 2
        steps.add("Wood shear at the end connection V'r = (2/3)·F'v·b·de·(de/d)²", Vr, "lb", expr=f"de = d − edge = {de:.2f} in",
                  ref="NDS Eq. 3.4-6")
        checks.append(check("Wood shear at the end bolts (effective depth)", be["R"], Vr, ref="NDS 3.4.3.3, Eq. 3.4-6", unit="lb",
                            note=f"connection within 5d of the end, de = {de:.2f} in"))
    lb_req = bg["R"] / (bw * Fcp)
    steps.head("Bearing")
    steps.add(f"Reaction ({bg['combo']})", bg["R"], "lb")
    steps.add("Required bearing length = R/(b·F'c⊥)", lb_req, "in", expr=f"wood width {bw:g} in, Fc⊥ = {Fcp:g} psi", ref="NDS 3.10.2")
    checks.append(check("Bearing length at supports", lb_req, brg, ref="NDS 3.10.2", unit="in", note="whole reaction on the wood plies"))

    e_plate = e_b - (d - dp) / 2
    limits = [
        limit("Bolt spacing ≤ 24 in", s_b, 24.0, ref="Practice, lateral support of the plate", unit="in", kind="max"),
        limit("Bolt spacing ≥ 4D", s_b, 4 * Db, ref="NDS Table 12.5.1B", unit="in"),
        limit("Wood edge distance, loaded edge ≥ 4D", e_b, 4 * Db, ref="NDS Table 12.5.1C", unit="in"),
        limit("Plate edge distance", e_plate, MIN_EDGE[Db], ref="AISC 360-22 Table J3.4", unit="in"),
    ]
    sm = summarize(checks)
    ok = sm["ok"] and all(x["ok"] for x in limits)
    notes = [
        "Load is shared in proportion to stiffness (wood E'·I, steel 29,000 ksi × I) with both parts centred on the same axis; "
        "the bolts are assumed tight enough for the parts to deflect together.",
        f"Creep: under dead load the wood stiffness is divided by Kcr = {kcr:g} (NDS 3.5.2), which raises the plate's share of dead load "
        f"from {ks:.2f} to {ks_lt:.2f}. Wood is checked with its short-term share of all loads, the plate with the long-term share of dead load.",
        "Plate bending: AISC 360-22 F11 for a rectangular bar with the unbraced length equal to the bolt spacing and Cb = 1.0, "
        "capped at first yield (Mn = Fy·S, so Mn/Ω = 0.6·Fy·S). F11 has no separate local buckling limit for a solid plate; "
        f"here d/t = {dp / tp:.0f}. Keep bolts near both edges of the plate, staggered or in pairs.",
        "Loads are assumed to be applied to the wood plies. The bolt spacing moves the plate's share into the plate; "
        "point loads need the extra bolts listed, grouped at the load.",
        "The plate stops short of the support: the end bolts return its reaction to the wood, and the wood carries the whole end shear and bearing."
        if not plate_bears else
        "The plate is taken to bear on the support with the wood. Bearing and local buckling of the plate edge at the support are not checked.",
        "Bolt values: NDS yield limit equations (Table 12.3.1A) for wood loaded perpendicular to grain (Kθ = 1.25), bolt Fyb = 45 ksi, "
        f"steel dowel bearing 1.5·Fu, wood specific gravity G = {G:g}; CD applied, Cg = CΔ = CM = Ct = 1.0.",
        "Dry service and normal temperature. Repetitive member, incising and flat use factors are 1.0. "
        "ASD combinations of ASCE 7-22 Section 2.4; CD from the shortest-duration load in each combination.",
        "Not checked: bolt bearing and tear-out in the plate (AISC J3), splitting from rows of bolts (NDS Appendix E), "
        "plate splices, and the supports.",
    ]
    if kind in ("lvl", "psl"):
        notes.append("Generic SCL design values; confirm with the product's evaluation report, including bolt values in the wide face.")
    return {
        "ok": bool(ok), "max_dcr": sm["max_dcr"], "governing": sm["governing"], "checks": checks, "limits": limits,
        "steps": steps.list(), "notes": notes, "span": L_ft,
        "wood": {"name": mem["name"], "kind": kind, "grade": mem["grade"], "b": bw, "d": d, "plies": n, "t": t_ply, "A": Aw, "S": Sw,
                 "I": Iw, "E": Ew, "plf": plf_w, "CF": CF},
        "steel": {"n": npl, "t": tp, "d": dp, "Fy": Fy_ksi, "A": As, "S": Ss, "I": Is, "plf": plf_s, "Ma": Ma_s / 12, "Va": Va_s,
                  "state": plate["state"], "d_t": dp / tp, "Lb_d_t2": plate["ratio"]},
        "share": {"wood": kw, "steel": ks, "steel_long": ks_lt, "EI": EI, "EI_long": EI_lt, "n": ES / Ew},
        "bolts": {"D": Db, "spacing": s_b, "per_station": n_st, "edge": e_b, "end": n_end, "Z": bolt["Z"], "mode": bolt["mode"],
                  "desc": bolt["desc"], "planes": bolt["planes"], "layers": bolt["layers"], "s_required": s_req,
                  "end_required": None if plate_bears else math.ceil(be["R"] / be["Zp"] - 1e-9),
                  "point_bolts": pt_bolts, "point_x": pt["x"] if pt else None},
        "deflection": {"live": d_live, "live_limit": L / lim_LL, "total": d_total, "total_limit": L / lim_TL,
                       "dead_immediate": d_dead_st, "dead_long": d_dead_lt, "kcr": kcr},
        "reaction": bg["R"], "bearing_required": lb_req, "plate_bears": plate_bears, "combos": rows, "plf": plf_w + plf_s,
        "diagram": {"x": [round(float(v) / 12, 3) for v in xs[::4]],
                    "M": [round(float(v) / 12, 1) for v in comb(max(combos, key=lambda c: float(comb(c['factors'], 0).max()))["factors"], 0)[::4]]},
    }
