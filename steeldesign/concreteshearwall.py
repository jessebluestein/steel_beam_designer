"""Concrete shear wall, in-plane, per ACI 318-19 (Chapter 11, and 18.10 for special structural walls).

Model: one rectangular wall pier, fixed at the base, loaded at a list of levels. Each level carries
a lateral force (wind W and seismic E, kip) and gravity load on the pier (D, L, Lr, S, kip). The base
shear, overturning moment and axial load are summed by load type and combined with the ASCE 7-22
strength combinations. The design section is the base of the wall.

Checks: in-plane shear (11.5.4, with the 18.10.3 shear amplification and 18.10.4.4 limit for special
walls), flexure with axial load by strain compatibility using every vertical bar (22.2, Table 21.2.2),
axial limit (22.4.2), minimum reinforcement, spacing and curtains (11.6, 11.7, 18.10.2), optional shear
friction at the base (22.9), and the special boundary element triggers of 18.10.6.

Units: kip, inch, ksi internally. Lengths in ft, thickness in inches, f'c in psi, moments reported
in kip-ft. The level load model (read_levels, base_actions, wall_combos) and the interaction helpers
(clip_curve, moment_at) are shared with masonryshearwall.py.
"""
from __future__ import annotations

import math

from .combos import strength_combos
from .common import DesignError, num, check, limit, Steps
from .slenderwall import BARS, ES, bar, beta1

GRAVITY = ("D", "L", "Lr", "S")
LATERAL = ("W", "E")
ECU = 0.003
DEFAULT_LEVELS = [
    {"h": 12, "W": 18, "E": 35, "D": 70, "L": 30, "Lr": 0, "S": 0},
    {"h": 24, "W": 18, "E": 55, "D": 70, "L": 30, "Lr": 0, "S": 0},
    {"h": 36, "W": 12, "E": 60, "D": 50, "L": 0, "Lr": 15, "S": 0},
]


# ------------------------------------------------------------------ shared level load model
def read_levels(model: dict, defaults=None) -> tuple:
    """Levels sorted by height and the wall height hw (ft)."""
    raw = model.get("levels")
    if raw is None:
        raw = defaults if defaults is not None else DEFAULT_LEVELS
    if not isinstance(raw, list) or not raw:
        raise DesignError("Enter at least one level with its height above the base.")
    if len(raw) > 60:
        raise DesignError("At most 60 levels.")
    levels = []
    for i, r in enumerate(raw):
        if not isinstance(r, dict):
            raise DesignError(f"Level {i + 1} is not a valid row.")
        lv = {"h": num(r.get("h"), f"Level {i + 1} height", 0.5, 2000)}
        for t in LATERAL:
            lv[t] = num(r.get(t), f"Level {i + 1} {t} force", -1e5, 1e5, default=0)
        for t in GRAVITY:
            lv[t] = num(r.get(t), f"Level {i + 1} {t} load", 0, 1e6, default=0)
        levels.append(lv)
    levels.sort(key=lambda x: x["h"])
    top = levels[-1]["h"]
    hw_in = model.get("hw")
    hw = num(hw_in, "Wall height hw", 1, 2000) if hw_in not in (None, "", 0) else top
    if hw < top - 1e-9:
        raise DesignError("Wall height hw cannot be less than the height of the top level.")
    return levels, hw


def base_actions(levels: list, self_weight: float) -> dict:
    """Unfactored base shear (kip), overturning moment (kip-ft) and axial load (kip) by load type."""
    V = {t: sum(lv[t] for lv in levels) for t in LATERAL}
    M = {t: sum(lv[t] * lv["h"] for lv in levels) for t in LATERAL}
    P = {t: sum(lv[t] for lv in levels) for t in GRAVITY}
    P["D"] += self_weight
    return {"V": V, "M": M, "P": P, "self_weight": self_weight}


def wall_combos(act: dict, model: dict) -> tuple:
    """ASCE 7-22 strength combinations of the base actions. Lateral load acts in either direction,
    so wind and seismic factors are used as magnitudes. Returns (rows, settings)."""
    sds = num(model.get("SDS"), "SDS", 0, 4, default=1.0)
    rho = num(model.get("rho"), "Redundancy factor ρ", 1, 1.3, default=1.0)
    P, V, M = act["P"], act["V"], act["M"]
    present = {"D"} | {t for t in ("L", "Lr", "S") if P[t] > 0}
    present |= {t for t in LATERAL if abs(V[t]) > 0 or abs(M[t]) > 0}
    stg = {"SDS": sds if "E" in present else 0.0, "rho": rho, "seismic_factor": "rho",
           "L_companion": 0.5 if model.get("live_half") else 1.0}
    seen, rows = set(), []
    for c in strength_combos(present, stg):
        f = {t: abs(v) if t in LATERAL else v for t, v in c["factors"].items()}
        key = tuple(sorted((t, round(v, 6)) for t, v in f.items()))
        if key in seen:
            continue
        seen.add(key)
        rows.append({"name": c["name"].replace("- ", "+ ").lstrip("-"), "ref": "ASCE 7-22 " + c["ref"], "factors": f,
                     "Pu": sum(f.get(t, 0.0) * P[t] for t in GRAVITY), "PuD": f.get("D", 0.0) * P["D"],
                     "Vu": abs(sum(f.get(t, 0.0) * V[t] for t in LATERAL)),
                     "Mu": abs(sum(f.get(t, 0.0) * M[t] for t in LATERAL)),
                     "seismic": "E" in f})
    return rows, {"SDS": sds, "rho": rho, "present": present}


# ------------------------------------------------------------------ interaction helpers
def clip_curve(pts: list, cap: float) -> list:
    """Cut an interaction polyline [(M, P), ...] at the axial limit P = cap."""
    out = []
    for i, (M, P) in enumerate(pts):
        if i:
            M0, P0 = pts[i - 1]
            if (P0 - cap) * (P - cap) < 0:
                t = (cap - P0) / (P - P0)
                out.append((M0 + t * (M - M0), cap))
        if P <= cap:
            out.append((M, P))
    return out


def moment_at(pts: list, Pu: float):
    """Moment on the polyline at axial load Pu (the least one where the curve crosses Pu more
    than once). None where Pu is outside the curve."""
    best = None
    for (M0, P0), (M1, P1) in zip(pts, pts[1:]):
        if min(P0, P1) - 1e-9 <= Pu <= max(P0, P1) + 1e-9:
            M = min(M0, M1) if abs(P1 - P0) < 1e-12 else M0 + (Pu - P0) / (P1 - P0) * (M1 - M0)
            best = M if best is None else min(best, M)
    return best


def c_values(lw: float, n: int = 320) -> list:
    lo, hi = 0.004 * lw, 4.0 * lw
    return [lo * (hi / lo) ** (i / (n - 1)) for i in range(n)]


# ------------------------------------------------------------------ section
class Section:
    """Rectangular wall section lw × t (in) with vertical bars [(x from one end, area)]."""

    def __init__(self, lw, t, fc_psi, fy, bars):
        self.lw, self.t, self.f, self.fy, self.bars = lw, t, fc_psi / 1000, fy, bars
        self.b1 = beta1(fc_psi)
        self.Ast = sum(a for _, a in bars)
        self.dt = max(x for x, _ in bars)
        self.Ag = lw * t
        self.Po = 0.85 * self.f * (self.Ag - self.Ast) + fy * self.Ast          # Eq. 22.4.2.2
        self.ety = fy / ES

    def point(self, c, fy_factor=1.0):
        """Nominal Pn (kip, compression +) and Mn (kip-in, about mid-length) for neutral axis depth c."""
        fy = self.fy * fy_factor
        a = min(self.b1 * c, self.lw)
        Cc = 0.85 * self.f * a * self.t
        Pn, Mn = Cc, Cc * (self.lw / 2 - a / 2)
        for x, A in self.bars:
            fs = max(-fy, min(fy, ES * ECU * (c - x) / c))
            if x < a and fs > 0:
                fs -= 0.85 * self.f                                              # concrete displaced by the bar
            Pn += A * fs
            Mn += A * fs * (self.lw / 2 - x)
        et = ECU * (self.dt - c) / c
        phi = min(0.9, max(0.65, 0.65 + 0.25 * (et - self.ety) / 0.003))        # Table 21.2.2, other than spirals
        return {"c": c, "a": a, "Cc": Cc, "Pn": Pn, "Mn": Mn, "eps_t": et, "phi": phi}

    def at_axial(self, P, fy_factor=1.0):
        """Nominal point with Pn = P (bisection on c; Pn rises with c)."""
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

    def curves(self):
        """Nominal and design interaction polylines [(M kip-in, P kip)], the design one cut at φPn,max."""
        pts = [self.point(c) for c in c_values(self.lw)]
        nominal = [(0.0, -self.Ast * self.fy)] + [(p["Mn"], p["Pn"]) for p in pts]
        design = [(0.0, -0.9 * self.Ast * self.fy)] + [(p["phi"] * p["Mn"], p["phi"] * p["Pn"]) for p in pts]
        cap = 0.65 * 0.80 * self.Po                                              # 22.4.2.1 with ties
        return nominal, clip_curve(design, cap), cap


def bar_layout(lw, s, area_per_position, n_end, A_end, d_end):
    """End bar groups lumped at d_end from each end, web bars at spacing s centred on the wall and
    kept clear of the end groups. Returns [(x, area, kind)]."""
    out = []
    if n_end:
        out += [(d_end, n_end * A_end, "end"), (lw - d_end, n_end * A_end, "end")]
    e0 = 2 * d_end if n_end else 3.0
    n = int(math.floor((lw - 2 * e0) / s + 1e-9)) + 1 if lw - 2 * e0 >= 0 else 0
    out += [(lw / 2 + (i - (n - 1) / 2) * s, area_per_position, "web") for i in range(n)]
    return sorted(out)


def alpha_c(hw_lw: float) -> float:
    """11.5.4.3: 3.0 for hw/lw ≤ 1.5, 2.0 for hw/lw ≥ 2.0, linear between."""
    return 3.0 if hw_lw <= 1.5 else 2.0 if hw_lw >= 2.0 else 3.0 - 2.0 * (hw_lw - 1.5)


def omega_w(hw_lw: float, ns: float) -> float:
    """Dynamic shear amplification ωv, 18.10.3.1.3."""
    if hw_lw < 2.0:
        return 1.0
    return 0.9 + ns / 10 if ns <= 6 else min(1.8, 1.3 + ns / 30)


SF_SURFACE = {   # coefficient of friction (Table 22.9.4.2) and whether the higher Vn limits apply (Table 22.9.4.4)
    "monolithic": (1.4, True, "concrete placed monolithically"),
    "roughened": (1.0, True, "hardened concrete, clean and roughened to about 1/4 in amplitude"),
    "smooth": (0.6, False, "hardened concrete, clean and not intentionally roughened"),
}


def analyze(model: dict) -> dict:
    lw_ft = num(model.get("lw"), "Wall length lw", 2, 200, default=16)
    t = num(model.get("t"), "Wall thickness", 4, 60, default=12)
    fc = num(model.get("fc"), "f'c", 2500, 15000, default=4000)
    fy = num(model.get("fy"), "fy", 40, 100, default=60)
    lam = num(model.get("lambda"), "λ", 0.75, 1.0, default=1.0)
    wc = num(model.get("wc"), "Concrete unit weight", 90, 160, default=150)
    vs, vdb, vab = bar(model.get("v_size", "#5"), "Vertical web bars")
    hs, hdb, hab = bar(model.get("h_size", "#5"), "Horizontal web bars")
    s_v = num(model.get("v_spacing"), "Vertical bar spacing", 3, 36, default=12)
    s_h = num(model.get("h_spacing"), "Horizontal bar spacing", 3, 36, default=12)
    curt = int(num(model.get("curtains"), "Curtains", 1, 2, default=2))
    n_end = int(num(model.get("end_count"), "End bars at each end", 0, 60, default=6))
    es, edb, eab = bar(model.get("end_size", "#8"), "End bars")
    d_end = num(model.get("end_dist"), "Distance to the end bar group", 1.5, 120, default=6)
    special = bool(model.get("special", False))
    phi60 = bool(model.get("phi_shear_060", False))
    individual = bool(model.get("individual_pier", False))
    do_sf = bool(model.get("shear_friction", False))
    surface = str(model.get("sf_surface", "roughened"))
    if surface not in SF_SURFACE:
        raise DesignError("Base joint surface must be 'monolithic', 'roughened' or 'smooth'.")
    be_method = str(model.get("be_method", "auto"))
    if be_method not in ("auto", "displacement", "stress"):
        raise DesignError("Boundary element method must be 'auto', 'displacement' or 'stress'.")
    du_ratio = num(model.get("du_ratio"), "δu/hw", 0, 0.1, default=0.007)

    lw = lw_ft * 12
    if n_end and 2 * d_end >= lw / 2:
        raise DesignError("The end bar groups overlap: reduce the distance from the wall end.")
    levels, hw_ft = read_levels(model)
    hw = hw_ft * 12
    ratio = hw / lw
    sw = wc * t / 12 * lw_ft * hw_ft / 1000 if model.get("self_weight", True) else 0.0
    act = base_actions(levels, sw)
    rows, stg = wall_combos(act, model)

    layout = bar_layout(lw, s_v, curt * vab, n_end, eab, d_end)
    if not layout:
        raise DesignError("The wall has no vertical bars: reduce the spacing or add end bars.")
    sec = Section(lw, t, fc, fy, [(x, a) for x, a, _ in layout])
    Acv = lw * t
    rf = math.sqrt(fc)                                   # psi
    rho_l = curt * vab / (s_v * t)
    rho_t = curt * hab / (s_h * t)
    fyt = min(fy, 100.0 if special else 60.0)            # Table 20.2.2.4(a)
    ac0 = alpha_c(ratio)
    nominal, design, Pmax = sec.curves()

    # shear amplification for special walls, 18.10.3.1
    ns_in = model.get("stories")
    ns = num(ns_in, "Stories above the base", 1, 200) if ns_in not in (None, "", 0) else float(len(levels))
    ns = max(ns, 0.007 * hw)
    amp_in = model.get("shear_amp")
    amp_user = num(amp_in, "Shear amplification Ωv ωv", 1, 3) if amp_in not in (None, "", 0) else None
    wv = omega_w(ratio, ns)

    cap_coef = 10.0 if (special and individual) else 8.0
    Vcap = cap_coef * rf * Acv / 1000
    mu_sf, sf_high, sf_text = SF_SURFACE[surface]
    for r in rows:
        Pu, Mu, Vu = r["Pu"], r["Mu"] * 12, r["Vu"]
        # flexure
        phiMn = moment_at(design, Pu) if Pu <= Pmax else None
        r["phiMn"] = (phiMn or 0.0) / 12
        r["flex_dcr"] = min(99.0, Mu / phiMn) if phiMn and phiMn > 0 else (0.0 if Mu == 0 and phiMn is not None else 99.0)
        r["axial_dcr"] = Pu / Pmax if Pu > 0 else 0.0
        # shear demand
        amp, Om = 1.0, 1.0
        if special and r["seismic"] and Vu > 0:
            if amp_user is not None:
                amp = amp_user
            else:
                if ratio > 1.5:
                    Mpr = sec.at_axial(Pu, 1.25)["Mn"]
                    Om = max(1.5, Mpr / Mu) if Mu > 0 else 1.5
                amp = min(3.0, Om * wv)
        r["amp"], r["Ve"] = amp, amp * Vu
        # shear strength, 11.5.4.3 and 11.5.4.4
        ac = ac0 if Pu >= 0 else max(0.0, 2 * (1 + Pu * 1000 / (500 * Acv)))
        Vn = min((ac * lam * rf + rho_t * fyt * 1000) * Acv / 1000, Vcap)
        phi_v = 0.60 if (phi60 and r["seismic"]) else 0.75
        r.update(alpha_c=ac, Vn=Vn, phi_v=phi_v, phiVn=phi_v * Vn, shear_dcr=r["Ve"] / (phi_v * Vn) if Vn > 0 else 99.0)
        # shear friction, 22.9
        if do_sf:
            fy_sf = min(fy, 60.0)
            Vsf = mu_sf * lam * (sec.Ast * fy_sf + (r["PuD"] if Pu >= 0 else Pu))
            f_psi = fc
            lim_sf = min(0.2 * f_psi, 480 + 0.08 * f_psi, 1600.0) if (sf_high and lam >= 1.0) else min(0.2 * f_psi, 800.0)
            Vsf = max(0.0, min(Vsf, lim_sf * Acv / 1000))
            r.update(Vn_sf=Vsf, sf_dcr=r["Ve"] / (0.75 * Vsf) if Vsf > 0 else (99.0 if r["Ve"] > 0 else 0.0))

    g_v = max(rows, key=lambda r: r["shear_dcr"])
    g_m = max(rows, key=lambda r: r["flex_dcr"])
    g_p = max(rows, key=lambda r: r["Pu"])
    Vmax = max(r["Ve"] for r in rows)

    checks = [
        check("In-plane shear", g_v["Ve"], g_v["phiVn"], "ACI 318-19 11.5.4.3" + (", 18.10.4" if special else ""), "kip",
              f"{g_v['name']}; φ = {g_v['phi_v']:.2f}, αc = {g_v['alpha_c']:.2f}" + (f", Ve = {g_v['amp']:.2f} Vu" if g_v["amp"] > 1 else "")
              + ("; Vn at the upper limit" if abs(g_v["Vn"] - Vcap) < 1e-9 else ""), "φ Acv (αc λ √f'c + ρt fyt)"),
        check("Flexure with axial load", g_m["Mu"], g_m["phiMn"], "ACI 318-19 22.2, 22.4, Table 21.2.2", "k-ft",
              f"{g_m['name']}; Pu = {g_m['Pu']:.1f} kip", "φMn at Pu, strain compatibility"),
        check("Axial compression", max(g_p["Pu"], 0.0), Pmax, "ACI 318-19 22.4.2.1", "kip", g_p["name"], "φ 0.80 Po, φ = 0.65"),
    ]
    if do_sf:
        g_s = max(rows, key=lambda r: r["sf_dcr"])
        checks.append(check("Shear friction at the base", g_s["Ve"], 0.75 * g_s["Vn_sf"], "ACI 318-19 22.9.4", "kip",
                            f"{g_s['name']}; μ = {mu_sf * lam:.2f}, {sf_text}", "φ μ (Avf fy + Nu), φ = 0.75"))

    # minimum reinforcement, spacing, curtains
    Vthr = 0.5 * 0.75 * ac0 * lam * rf * Acv / 1000
    low_shear = Vmax <= Vthr + 1e-9
    small = lambda db: db <= 0.625 + 1e-9 and fy >= 60
    if low_shear:
        rl_min, rt_min = (0.0012 if small(vdb) else 0.0015), (0.0020 if small(hdb) else 0.0025)
        rref = "ACI 318-19 Table 11.6.1"
        rt_req = 0.0
    else:
        rt_min = 0.0025
        rt_req = max(0.0025, max((r["Ve"] / r["phi_v"] * 1000 / Acv - r["alpha_c"] * lam * rf) / (fyt * 1000) for r in rows))
        eq = 0.0025 + 0.5 * (2.5 - ratio) * (rho_t - 0.0025)
        rl_min = max(0.0025, min(eq, rt_req))
        rref = "ACI 318-19 11.6.2"
    sp_note = ""
    if special:
        if Vmax > lam * rf * Acv / 1000:
            rl_min, rt_min = max(rl_min, 0.0025), max(rt_min, 0.0025)
            rref += ", 18.10.2.1"
        else:
            sp_note = "Vu ≤ λ√f'c Acv: 18.10.2.1 allows the 11.6 minimum"
    sv_max = min(3 * t, 18.0) if low_shear else min(3 * t, 18.0, lw / 3)
    sh_max = min(3 * t, 18.0) if low_shear else min(3 * t, 18.0, lw / 5)
    two_reason = []
    if t > 10:
        two_reason.append("h > 10 in (11.7.2.3)")
    if special and Vmax > 2 * lam * rf * Acv / 1000:
        two_reason.append("Vu > 2λ√f'c Acv (18.10.2.2)")
    if special and ratio >= 2.0:
        two_reason.append("hw/lw ≥ 2.0 (18.10.2.2)")
    lims = [
        limit("Vertical web steel ratio ρl", 100 * rho_l, 100 * rl_min, rref, "%", "min", sp_note or ("Vu ≤ 0.5φVc" if low_shear else "Vu > 0.5φVc: Eq. 11.6.2, not less than 0.25%")),
        limit("Horizontal web steel ratio ρt", 100 * rho_t, 100 * rt_min, rref, "%", "min", sp_note),
        limit("Vertical bar spacing", s_v, sv_max, "ACI 318-19 11.7.2.1" + (", 18.10.2.1" if special else ""), "in", "max", "3h, 18 in" + ("" if low_shear else ", lw/3")),
        limit("Horizontal bar spacing", s_h, sh_max, "ACI 318-19 11.7.3.1" + (", 18.10.2.1" if special else ""), "in", "max", "3h, 18 in" + ("" if low_shear else ", lw/5")),
        limit("Curtains of web reinforcement", curt, 2 if two_reason else 1, "ACI 318-19 11.7.2.3" + (", 18.10.2.2" if special else ""), "", "min",
              "two required: " + "; ".join(two_reason) if two_reason else "one curtain is permitted"),
    ]

    # special boundary elements, 18.10.6
    boundary = None
    hu = levels[0]["h"] * 12
    if special:
        seis = [r for r in rows if r["seismic"]]
        if seis:
            gb = max(seis, key=lambda r: r["Pu"])
            c = sec.at_axial(gb["Pu"])["c"]
            Sg, Ag = t * lw ** 2 / 6, lw * t
            for r in seis:
                r["stress"] = r["Pu"] / Ag + r["Mu"] * 12 / Sg
            gs = max(seis, key=lambda r: r["stress"])
            dr = max(du_ratio, 0.005)
            c_lim = lw / (600 * 1.5 * dr)
            method = be_method if be_method != "auto" else ("displacement" if ratio >= 2.0 else "stress")
            req_d, req_s = c >= c_lim, gs["stress"] > 0.2 * fc / 1000
            required = req_d if method == "displacement" else req_s
            g_e = max(seis, key=lambda r: r["Mu"])
            extent = max(lw, g_e["Mu"] * 12 / (4 * g_e["Vu"])) if g_e["Vu"] > 0 else lw
            Ve_max = max(r["Ve"] for r in seis)
            dc = max(0.015, 0.01 * (4 - (lw / t) * (c / t) / 50 - Ve_max * 1000 / (8 * rf * Acv)))
            boundary = {"method": method, "required": bool(required), "combo": gb["name"], "Pu": gb["Pu"], "c": c, "c_limit": c_lim,
                        "du_ratio": dr, "required_displacement": bool(req_d), "displacement_applies": ratio >= 2.0,
                        "stress": gs["stress"] * 1000, "stress_combo": gs["name"], "stress_limit": 0.2 * fc, "stress_stop": 0.15 * fc,
                        "required_stress": bool(req_s), "length": max(c - 0.1 * lw, c / 2), "extent": extent / 12,
                        "c_over_lw": c / lw, "drift_capacity": dc, "b_min_hu": hu / 16, "b_min_c": math.sqrt(0.025 * c * lw)}
            if required:
                lims.append(limit("Boundary element width b", t, hu / 16, "ACI 318-19 18.10.6.4(b)", "in", "min", f"hu/16 with hu = {hu / 12:g} ft (lowest level)"))
                if ratio >= 2.0 and c / lw >= 0.375:
                    lims.append(limit("Boundary element width, c/lw ≥ 3/8", t, 12.0, "ACI 318-19 18.10.6.4(c)", "in", "min"))
                if method == "displacement":
                    lims.append(limit("Compression zone width b", t, math.sqrt(0.025 * c * lw), "ACI 318-19 18.10.6.2(b)(ii)", "in", "min", "√(0.025 c lw)"))
                    lims.append(limit("Drift capacity δc/hw", 100 * dc, 150 * dr, "ACI 318-19 18.10.6.2(b)(iii)", "%", "min", "δc/hw ≥ 1.5 δu/hw"))

    # ------------------------------------------------------------------ steps
    stp = Steps()
    stp.head("Base actions (unfactored)")
    for tkey, nm in (("W", "wind"), ("E", "seismic")):
        if tkey in stg["present"]:
            stp.add(f"V {nm}", act["V"][tkey], "kip", "Σ F at the levels")
            stp.add(f"M {nm}", act["M"][tkey], "k-ft", "Σ F × height")
    stp.add("Wall self weight", sw, "kip", f"{wc:g} pcf × {t:g}/12 × {lw_ft:g} × {hw_ft:g} ft" if sw else "not included")
    stp.add("P dead", act["P"]["D"], "kip", "Σ D + self weight")
    for tkey in ("L", "Lr", "S"):
        if act["P"][tkey] > 0:
            stp.add(f"P {tkey}", act["P"][tkey], "kip", "Σ at the levels")
    stp.head("Section")
    stp.add("Acv", Acv, "in²", f"lw h = {lw:g} × {t:g}")
    stp.add("hw/lw", ratio, "", f"{hw_ft:g} / {lw_ft:g}")
    stp.add("αc", ac0, "", "3.0 for hw/lw ≤ 1.5, 2.0 for hw/lw ≥ 2.0, linear between", "ACI 11.5.4.3")
    stp.add("ρt", rho_t, "", f"{curt} × {hab:g} / ({s_h:g} × {t:g})")
    stp.add("ρl (web)", rho_l, "", f"{curt} × {vab:g} / ({s_v:g} × {t:g})")
    stp.add("Ast, all vertical bars", sec.Ast, "in²", f"{sum(1 for b in layout if b[2] == 'web')} web positions × {curt * vab:g}" + (f" + 2 × {n_end} {es}" if n_end else ""))
    stp.head(f"Shear: {g_v['name']}")
    stp.add("Vu", g_v["Vu"], "kip", "factored base shear")
    if special and g_v["amp"] != 1.0:
        stp.add("Ve", g_v["Ve"], "kip", f"Ωv ωv Vu = {g_v['amp']:.3f} Vu ≤ 3 Vu" + (f", ωv = {wv:.2f}, ns = {ns:.2f}" if amp_user is None else " (entered)"), "ACI 18.10.3.1")
    stp.add("Vn", g_v["Vn"], "kip", f"({g_v['alpha_c']:.2f} × {lam:g} × √{fc:g} + {rho_t:.5f} × {fyt * 1000:g}) × {Acv:g} / 1000, not more than {Vcap:.1f}", "ACI Eq. 11.5.4.3")
    stp.add("Upper limit on Vn", Vcap, "kip", f"{cap_coef:g} √f'c Acv", "ACI 18.10.4.4" if special else "ACI 11.5.4.2")
    stp.add("φVn", g_v["phiVn"], "kip", f"φ = {g_v['phi_v']:.2f}", "ACI 21.2.4.1" if g_v["phi_v"] < 0.75 else "ACI Table 21.2.1")
    stp.head(f"Flexure and axial: {g_m['name']}")
    pt = sec.at_axial(g_m["Pu"])
    stp.add("Pu", g_m["Pu"], "kip", "factored axial load at the base")
    stp.add("Mu", g_m["Mu"], "k-ft", "factored overturning moment at the base")
    stp.add("Po", sec.Po, "kip", "0.85 f'c (Ag − Ast) + fy Ast", "ACI Eq. 22.4.2.2")
    stp.add("φPn,max", Pmax, "kip", "0.65 × 0.80 Po", "ACI 22.4.2.1")
    stp.add("c at Pn = Pu", pt["c"], "in", "neutral axis depth for nominal strength, εcu = 0.003")
    stp.add("εt at the far bars", pt["eps_t"], "", "0.003 (dt − c)/c", "ACI 21.2.2")
    stp.add("Mn at Pn = Pu", pt["Mn"] / 12, "k-ft", "concrete block 0.85 f'c β1 c h plus every vertical bar")
    stp.add("φMn at φPn = Pu", g_m["phiMn"], "k-ft", "from the design interaction curve", "ACI Table 21.2.2")
    stp.head("Minimum reinforcement")
    stp.add("0.5 φ αc λ √f'c Acv", Vthr, "kip", "threshold for Table 11.6.1", "ACI 11.6.1")
    stp.add("ρl minimum", rl_min, "", "Table 11.6.1" if low_shear else f"max(0.0025, min(0.0025 + 0.5(2.5 − hw/lw)(ρt − 0.0025), ρt required = {rt_req:.5f}))", rref)
    stp.add("ρt minimum", rt_min, "", "", rref)
    if do_sf:
        stp.head(f"Shear friction: {g_s['name']}")
        stp.add("Avf", sec.Ast, "in²", "all vertical bars crossing the base")
        stp.add("Nu", g_s["PuD"] if g_s["Pu"] >= 0 else g_s["Pu"], "kip", "factored dead load only (permanent compression)" if g_s["Pu"] >= 0 else "net tension", "ACI 22.9.4.5")
        stp.add("Vn", g_s["Vn_sf"], "kip", f"μ (Avf fy + Nu), μ = {mu_sf * lam:.2f}, fy ≤ 60 ksi, within the Table 22.9.4.4 limit", "ACI 22.9.4.2")
    if boundary:
        b = boundary
        stp.head("Special boundary elements")
        stp.add("c", b["c"], "in", f"largest neutral axis depth, {b['combo']}, Pu = {b['Pu']:.1f} kip at Mn", "ACI 18.10.6.2")
        stp.add("lw / (600 × 1.5 δu/hw)", b["c_limit"], "in", f"δu/hw = {b['du_ratio']:.4f} (not less than 0.005)", "ACI Eq. 18.10.6.2a")
        stp.add("Extreme fibre stress", b["stress"], "psi", f"Pu/Ag + Mu/Sg, {b['stress_combo']}; limit 0.2 f'c = {0.2 * fc:.0f} psi", "ACI 18.10.6.3")
        stp.add("Boundary element length", b["length"], "in", "max(c − 0.1 lw, c/2)", "ACI 18.10.6.4(a)")
        stp.add("Height above the base", b["extent"], "ft", "max(lw, Mu/4Vu)", "ACI 18.10.6.2(b)")

    notes = [
        "One rectangular wall pier, fixed at the base and designed at the base section. Lateral forces and gravity loads at the levels are summed by load type and combined with the ASCE 7-22 strength combinations; lateral load is taken in either direction and the wall is symmetric.",
        "Flexure uses strain compatibility with εcu = 0.003, the rectangular stress block and every vertical bar (web bars at their spacing, end bars lumped at their centroid). The design curve is cut at φPn,max = 0.65 × 0.80 Po. Slenderness and out-of-plane bending are not included: see the slender wall module.",
        f"Seismic effects use ρ = {stg['rho']:g} on the horizontal effect and Ev = 0.2 SDS D in the dead load factor (SDS = {stg['SDS']:g}). Enter E as the unfactored horizontal seismic force QE.",
        "Shear friction counts all vertical bars crossing the base as Avf and adds only the factored dead load as permanent compression. The same bars also resist flexure." if do_sf else "Shear friction at the base joint is not checked (option off).",
    ]
    if special:
        notes.append("Special structural wall: the seismic design shear is Ve = Ωv ωv Vu ≤ 3Vu (18.10.3.1) with Ωv = max(Mpr/Mu, 1.5) for hw/lw > 1.5, Mpr computed with 1.25 fy at the combination axial load, unless an amplification is entered. Wind combinations are not amplified.")
        if boundary:
            b = boundary
            if b["required"]:
                notes.append(f"Special boundary elements are required by the {b['method']} method: provide them over at least {b['length']:.1f} in from each end"
                             + (f" and {b['extent']:.1f} ft above the base" if b["method"] == "displacement" else f", continued until the stress drops below 0.15 f'c = {b['stress_stop']:.0f} psi")
                             + ". Transverse reinforcement of 18.10.6.4 (hoops, crossties, spacing, Ash) and horizontal bar anchorage in the boundary are not designed here.")
            else:
                notes.append("Special boundary elements are not required by the selected method. Where the end bar ratio exceeds 400/fy, 18.10.6.5 still requires boundary ties: not checked here.")
            if not b["displacement_applies"]:
                notes.append("hw/lw is less than 2.0, so the displacement method of 18.10.6.2 does not apply; the stress method of 18.10.6.3 governs.")
        else:
            notes.append("No seismic load is entered, so the boundary element triggers were not evaluated.")
    if phi60:
        notes.append("φ = 0.60 is used for shear in seismic combinations (21.2.4.1): for walls whose nominal shear strength is less than the shear at nominal flexural strength.")
    notes.append("Not checked: overturning, sliding and the foundation; openings, coupling beams and wall piers of 18.10.8; flanges; construction joints other than the optional shear friction check; development and splices (18.10.2.3); termination of bars (18.10.2.3); out-of-plane loads; drift.")

    allc = checks + lims
    gov = max(checks, key=lambda c: c["dcr"])
    k = 1 / 12
    return {
        "ok": all(c["ok"] for c in allc), "dcr": gov["dcr"], "governing": gov["name"],
        "governing_combo": {"shear": g_v["name"], "flexure": g_m["name"], "axial": g_p["name"]},
        "checks": checks, "limits": lims, "combos": rows,
        "section": {"lw": lw_ft, "t": t, "hw": hw_ft, "ratio": ratio, "Acv": Acv, "alpha_c": ac0, "rho_l": rho_l, "rho_t": rho_t,
                    "Ast": sec.Ast, "Po": sec.Po, "phiPn_max": Pmax, "curtains": curt, "special": special, "Vn_limit": Vcap,
                    "vertical": f"{vs} at {s_v:g} in" + (" each face" if curt == 2 else ""),
                    "horizontal": f"{hs} at {s_h:g} in" + (" each face" if curt == 2 else ""),
                    "end": f"{n_end} {es} each end" if n_end else "no end bars", "end_dist": d_end, "end_count": n_end,
                    "v_spacing": s_v, "h_spacing": s_h},
        "bars": [{"x": x, "As": a, "kind": kd} for x, a, kd in layout],
        "levels": levels, "base": act,
        "curve": {"design": [[m * k, p] for m, p in design] + [[0.0, Pmax]], "nominal": [[m * k, p] for m, p in nominal]},
        "boundary": boundary, "steps": stp.list(), "notes": notes,
    }
