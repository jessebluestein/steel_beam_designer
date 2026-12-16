"""Reinforced concrete column per ACI 318-19 (strength design).

Rectangular columns with bars around the perimeter and circular columns with bars on a
circle. Capacity is found by strain compatibility (εcu = 0.003, rectangular stress block,
elastic-plastic steel, concrete displaced by bars deducted). Biaxial bending is solved
directly: the neutral axis angle and depth are iterated until the nominal resultant is
parallel to the factored load vector, and the capacity ratio is measured along that ray.
Slenderness is handled with the nonsway moment magnifier of 6.6.4.5.

Units: kip, inch, ksi internally; f'c in psi, moments in k-ft, unbraced lengths in ft.
Axial compression is positive. Mx bends the column about the x axis (compression on the
+y face, depth h); My bends it about the y axis (depth b).
"""
from __future__ import annotations

import math

from .combos import strength_combos
from .common import DesignError, num, check, limit, Steps
from .concretebeam import BARS, ES, beta1

ECU = 0.003
TYPES = ("D", "L", "Lr", "S", "R", "W", "E")


def _bar(size, label):
    s = str(size).strip()
    if not s.startswith("#"):
        s = "#" + s
    if s not in BARS:
        raise DesignError(f"{label}: unknown bar size '{size}'.")
    return s, BARS[s][0], BARS[s][1]


# ----------------------------------------------------------------------------- section
def rect_bars(b, h, nx, ny, edge, Ab):
    """Perimeter layout: nx bars on each face parallel to x, ny on each side face, corners shared."""
    xs = [-b / 2 + edge + (b - 2 * edge) * i / (nx - 1) for i in range(nx)]
    ys = [-h / 2 + edge + (h - 2 * edge) * j / (ny - 1) for j in range(ny)]
    pts = [(x, ys[0], Ab) for x in xs] + [(x, ys[-1], Ab) for x in xs]
    pts += [(xs[0], y, Ab) for y in ys[1:-1]] + [(xs[-1], y, Ab) for y in ys[1:-1]]
    return pts


def circ_bars(Rb, n, Ab, rot=0.0):
    """n bars equally spaced on radius Rb; the first bar sits on the +y axis, turned by rot."""
    return [(Rb * math.sin(rot + 2 * math.pi * i / n), Rb * math.cos(rot + 2 * math.pi * i / n), Ab) for i in range(n)]


def make_section(kind, fc, fy, bars, b=0.0, h=0.0, D=0.0):
    """Section record used by the strain-compatibility routines."""
    Ast = sum(a for _, _, a in bars)
    if kind == "circ":
        Ag, Igx = math.pi * D * D / 4, math.pi * D ** 4 / 64
        Igy = Igx
    else:
        Ag, Igx, Igy = b * h, b * h ** 3 / 12, h * b ** 3 / 12
    return {"kind": kind, "b": b, "h": h, "D": D, "bars": bars, "Ast": Ast, "Ag": Ag, "Igx": Igx, "Igy": Igy,
            "fc": fc / 1000.0, "fy": fy, "b1": beta1(fc)}


def _clip(poly, nx, ny, t):
    """Area and first moments of the part of a convex polygon with x·nx + y·ny ≥ t."""
    out = []
    m = len(poly)
    for i in range(m):
        x1, y1 = poly[i]
        x2, y2 = poly[(i + 1) % m]
        s1, s2 = x1 * nx + y1 * ny - t, x2 * nx + y2 * ny - t
        if s1 >= 0:
            out.append((x1, y1))
        if (s1 > 0 > s2) or (s1 < 0 < s2):
            k = s1 / (s1 - s2)
            out.append((x1 + k * (x2 - x1), y1 + k * (y2 - y1)))
    A = Sx = Sy = 0.0
    m = len(out)
    for i in range(m):
        x1, y1 = out[i]
        x2, y2 = out[(i + 1) % m]
        cr = x1 * y2 - x2 * y1
        A += cr
        Sx += (x1 + x2) * cr
        Sy += (y1 + y2) * cr
    return A / 2, Sx / 6, Sy / 6          # area, ∫x dA, ∫y dA


def point(sec, theta, c):
    """Nominal resultants for a neutral axis at depth c from the extreme compression fibre.

    theta is the direction of the compression fibre measured from +y toward +x (0: pure Mx,
    π/2: pure My). Returns Pn (kip), Mnx, Mny (kip-in) and the net tensile strain εt.
    """
    nx, ny = math.sin(theta), math.cos(theta)
    f = sec["fc"]
    if sec["kind"] == "circ":
        R = sec["D"] / 2
        dmax = R
        a = min(sec["b1"] * c, 2 * R)
        ang = math.acos(max(-1.0, min(1.0, (R - a) / R)))
        A = R * R * (ang - math.sin(ang) * math.cos(ang))
        S = 2.0 / 3.0 * R ** 3 * math.sin(ang) ** 3          # first moment about the centre
        Sx, Sy = S * nx, S * ny
    else:
        b, h = sec["b"], sec["h"]
        dmax = abs(nx) * b / 2 + abs(ny) * h / 2
        a = min(sec["b1"] * c, 2 * dmax)
        A, Sx, Sy = _clip(((-b / 2, -h / 2), (b / 2, -h / 2), (b / 2, h / 2), (-b / 2, h / 2)), nx, ny, dmax - a)
    P = 0.85 * f * A
    Mx, My = 0.85 * f * Sy, 0.85 * f * Sx
    fy = sec["fy"]
    dt = 0.0
    for x, y, Ab in sec["bars"]:
        d = dmax - (x * nx + y * ny)
        dt = max(dt, d)
        fs = max(-fy, min(fy, ES * ECU * (c - d) / c))
        if d < a:
            fs -= 0.85 * f                                   # concrete displaced by the bar
        P += Ab * fs
        Mx += Ab * fs * y
        My += Ab * fs * x
    return P, Mx, My, ECU * (dt - c) / c


def phi_factor(eps_t, fy, spiral=False):
    """ACI 318-19 Table 21.2.2."""
    p0 = 0.75 if spiral else 0.65
    ety = fy / ES
    return min(0.9, max(p0, p0 + (0.9 - p0) * (eps_t - ety) / 0.003))


def axial_limits(sec, spiral=False):
    """Po (22.4.2.2), Pn,max (22.4.2.1), φPn,max and the nominal tension strength."""
    Po = 0.85 * sec["fc"] * (sec["Ag"] - sec["Ast"]) + sec["fy"] * sec["Ast"]
    k = 0.85 if spiral else 0.80
    p0 = 0.75 if spiral else 0.65
    return {"Po": Po, "Pn_max": k * Po, "phiPn_max": p0 * k * Po, "Pnt": sec["fy"] * sec["Ast"], "k": k, "phi_c": p0}


def _depth(sec, theta):
    if sec["kind"] == "circ":
        return sec["D"]
    return abs(math.sin(theta)) * sec["b"] + abs(math.cos(theta)) * sec["h"]


def _dt(sec, theta):
    nx, ny = math.sin(theta), math.cos(theta)
    dmax = _depth(sec, theta) / 2
    return max(dmax - (x * nx + y * ny) for x, y, _ in sec["bars"])


def _solve_c(fn, lo, hi, it=48):
    """Bisection in log c for an increasing function fn."""
    llo, lhi = math.log(lo), math.log(hi)
    for _ in range(it):
        mid = (llo + lhi) / 2
        if fn(math.exp(mid)) > 0:
            lhi = mid
        else:
            llo = mid
    return math.exp((llo + lhi) / 2)


def c_for_axial(sec, theta, P):
    """Neutral axis depth giving nominal axial force P at this neutral axis angle."""
    D = _depth(sec, theta)
    return _solve_c(lambda c: point(sec, theta, c)[0] - P, 1e-3 * D, 1e3 * D)


def diagram(sec, theta, spiral=False, n=64):
    """Uniaxial interaction curve at a fixed neutral axis angle (0: about x, π/2: about y).

    Returns nominal and design points ordered from pure tension to pure compression, the
    design curve cut off at φPn,max, and the usual control points. Moments in k-ft.
    """
    D, dt = _depth(sec, theta), _dt(sec, theta)
    ety = sec["fy"] / ES
    lim = axial_limits(sec, spiral)
    special = {"Balanced (εt = εty)": ECU / (ECU + ety) * dt,
               "Tension-controlled (εt = εty + 0.003)": ECU / (2 * ECU + ety) * dt,
               "Pure bending": c_for_axial(sec, theta, 0.0)}
    cs = [D * (0.02 + 1.38 * i / (n - 1)) for i in range(n)] + [D * k for k in (1.6, 2, 3, 5, 10, 40, 1000)] + list(special.values())
    cs = sorted(set(cs))
    proj = lambda Mx, My: (Mx * math.cos(theta) + My * math.sin(theta)) / 12
    nominal = [[0.0, -lim["Pnt"]]]
    design = [[0.0, -0.9 * lim["Pnt"]]]
    rows = []
    for c in cs:
        P, Mx, My, et = point(sec, theta, c)
        ph = phi_factor(et, sec["fy"], spiral)
        M = max(0.0, proj(Mx, My))
        nominal.append([M, P])
        design.append([ph * M, ph * P])
        rows.append((c, P, M, et, ph))
    nominal.append([0.0, lim["Po"]])
    design.append([0.0, lim["phi_c"] * lim["Po"]])
    cut, cap = [], lim["phiPn_max"]
    for i, (M, P) in enumerate(design):
        if P <= cap:
            cut.append([M, P])
            continue
        M0, P0 = design[i - 1]
        k = (cap - P0) / (P - P0) if P != P0 else 0.0
        cut.append([M0 + k * (M - M0), cap])
        break
    cut.append([0.0, cap])
    ctrl = [{"name": "Pure compression Po", "c": None, "Pn": lim["Po"], "Mn": 0.0, "eps_t": -ECU, "phi": lim["phi_c"],
             "phiPn": lim["phi_c"] * lim["Po"], "phiMn": 0.0},
            {"name": f"Maximum axial, {lim['k']:.2f} Po", "c": None, "Pn": lim["Pn_max"], "Mn": 0.0, "eps_t": None, "phi": lim["phi_c"],
             "phiPn": cap, "phiMn": 0.0}]
    for name, c in special.items():
        P, Mx, My, et = point(sec, theta, c)
        ph = phi_factor(et, sec["fy"], spiral)
        M = proj(Mx, My)
        P = 0.0 if abs(P) < 1e-6 else P
        ctrl.append({"name": name, "c": c, "Pn": P, "Mn": M, "eps_t": et, "phi": ph, "phiPn": ph * P, "phiMn": ph * M})
    ctrl.append({"name": "Pure tension", "c": None, "Pn": -lim["Pnt"], "Mn": 0.0, "eps_t": None, "phi": 0.9, "phiPn": -0.9 * lim["Pnt"], "phiMn": 0.0})
    return {"nominal": nominal, "design_uncut": design, "design": cut, "control": ctrl, "dt": dt}


def ray_capacity(sec, Pu, Mux, Muy, spiral=False):
    """Design strength along the load ray (same eccentricities) and the capacity ratio.

    Pu kip (compression positive), Mux and Muy in k-ft; signs of the moments are ignored
    because the layouts are symmetric. Returns the nominal point parallel to the load, φ,
    the design point and ratio = |load| / |design strength|, with φPn,max as an upper bound
    on axial compression.
    """
    lim = axial_limits(sec, spiral)
    mx, my = abs(Mux) * 12, abs(Muy) * 12
    Mu = math.hypot(mx, my)
    scale = lim["Po"]
    out = {"Pu": Pu, "Mux": abs(Mux), "Muy": abs(Muy), "theta": 0.0, "c": None, "eps_t": None}
    if Mu < 1e-9 * scale and abs(Pu) < 1e-9 * scale:
        return {**out, "ratio": 0.0, "phi": lim["phi_c"], "phiPn": lim["phiPn_max"], "phiMnx": 0.0, "phiMny": 0.0, "axial_cap": False}
    if Mu < 1e-7 * abs(Pu):                               # concentric (moment in kip-in against kip)
        if Pu > 0:
            return {**out, "ratio": Pu / lim["phiPn_max"], "phi": lim["phi_c"], "phiPn": lim["phiPn_max"], "phiMnx": 0.0, "phiMny": 0.0, "axial_cap": True}
        return {**out, "ratio": -Pu / (0.9 * lim["Pnt"]), "phi": 0.9, "phiPn": -0.9 * lim["Pnt"], "phiMnx": 0.0, "phiMny": 0.0, "axial_cap": False}
    ux, uy = mx / Mu, my / Mu
    target = math.atan2(Pu, Mu)
    alpha = math.atan2(my, mx)

    def inner(theta):
        D = _depth(sec, theta)

        def fn(c):
            P, Mx, My, _ = point(sec, theta, c)
            return math.atan2(P, Mx * ux + My * uy) - target
        c = _solve_c(fn, 1e-3 * D, 1e3 * D, 44)
        return c, point(sec, theta, c)

    if alpha < 1e-9:
        theta = 0.0
    elif alpha > math.pi / 2 - 1e-9:
        theta = math.pi / 2
    else:
        lo, hi = 0.0, math.pi / 2
        for _ in range(30):
            theta = (lo + hi) / 2
            _, (P, Mx, My, _e) = inner(theta)
            if math.atan2(My, Mx) > alpha:
                hi = theta
            else:
                lo = theta
            if hi - lo < 2e-7:
                break
        theta = (lo + hi) / 2
    c, (P, Mx, My, et) = inner(theta)
    ph = phi_factor(et, sec["fy"], spiral)
    L2 = Pu * Pu + mx * mx + my * my
    lam = ph * (P * Pu + Mx * mx + My * my) / L2          # design strength = lam × load
    ratio = 1 / lam if lam > 1e-12 else 99.0
    capped = Pu > 0 and Pu / lim["phiPn_max"] > ratio
    if capped:
        ratio = Pu / lim["phiPn_max"]
    return {**out, "ratio": ratio, "phi": ph, "theta": math.degrees(theta), "c": c, "eps_t": et,
            "phiPn": Pu / ratio, "phiMnx": abs(Mux) / ratio, "phiMny": abs(Muy) / ratio,
            "Pn": P, "Mnx": Mx / 12, "Mny": My / 12, "axial_cap": bool(capped)}


def contour(sec, Pu, spiral=False, n=13):
    """φMnx-φMny contour at a design axial force Pu (k-ft)."""
    pts = []
    for i in range(n):
        theta = math.pi / 2 * i / (n - 1)
        D = _depth(sec, theta)

        def fn(c):
            P, _, _, et = point(sec, theta, c)
            return phi_factor(et, sec["fy"], spiral) * P - Pu
        c = _solve_c(fn, 1e-3 * D, 1e3 * D, 40)
        P, Mx, My, et = point(sec, theta, c)
        ph = phi_factor(et, sec["fy"], spiral)
        pts.append([max(0.0, ph * Mx / 12), max(0.0, ph * My / 12)])
    return pts


# ----------------------------------------------------------------------------- slenderness
def magnifier(Pu, M, h, klu, EcIg, beta_dns, m1m2):
    """Nonsway moment magnifier, ACI 318-19 6.6.4.5. Pu kip, M k-ft, h and klu in inches.

    Returns M2,min, the moment used, Cm, Pc, δ and Mc = δ M2. M1/M2 is negative for single
    curvature. δ is None when Pu reaches 0.75 Pc.
    """
    M2min = Pu * (0.6 + 0.03 * h) / 12
    governs = abs(M) < M2min
    M2 = max(abs(M), M2min)
    Cm = 1.0 if governs else 0.6 - 0.4 * m1m2
    EI = 0.4 * EcIg / (1 + beta_dns)
    Pc = math.pi ** 2 * EI / klu ** 2
    base = {"M2min": M2min, "M2": M2, "Cm": Cm, "EI": EI, "Pc": Pc, "min_governs": governs}
    if Pu >= 0.75 * Pc:
        return {**base, "delta": None, "Mc": None, "delta_plain": None, "Mc_plain": None}
    amp = 1 - Pu / (0.75 * Pc)
    d = max(1.0, Cm / amp)
    dp = max(1.0, (0.6 - 0.4 * m1m2) / amp)       # without the minimum moment
    return {**base, "delta": d, "Mc": d * M2, "delta_plain": dp, "Mc_plain": dp * abs(M)}


# ----------------------------------------------------------------------------- loads
def _f(v):
    try:
        x = float(v)
        return x if math.isfinite(x) else 0.0
    except (TypeError, ValueError):
        return 0.0


def _load_cases(model):
    mode = model.get("load_mode", "service")
    cases = []
    if mode == "factored":
        for i, r in enumerate(model.get("cases") or []):
            cases.append({"name": str(r.get("name") or f"Case {i + 1}"), "Pu": _f(r.get("Pu")), "Mux": _f(r.get("Mux")), "Muy": _f(r.get("Muy")), "sustained": None})
        if not cases:
            raise DesignError("Enter at least one factored load case.")
        return cases, mode
    by = {}
    for r in model.get("loads") or [{"type": "D", "P": 200, "Mx": 40, "My": 0}, {"type": "L", "P": 120, "Mx": 30, "My": 0}]:
        t = r.get("type", "D")
        if t not in TYPES:
            raise DesignError(f"Unknown load type '{t}'.")
        v = by.setdefault(t, [0.0, 0.0, 0.0])
        v[0] += _f(r.get("P"))
        v[1] += _f(r.get("Mx"))
        v[2] += _f(r.get("My"))
    by = {t: v for t, v in by.items() if any(abs(x) > 1e-12 for x in v)}
    if not by:
        raise DesignError("Enter at least one service load.")
    for cb in strength_combos(set(by), model.get("settings") or {}):
        fac = cb["factors"]
        P, Mx, My = (sum(fac.get(t, 0.0) * by[t][k] for t in by) for k in range(3))
        cases.append({"name": cb["name"], "ref": cb["ref"], "Pu": P, "Mux": Mx, "Muy": My,
                      "sustained": fac.get("D", 0.0) * by.get("D", [0.0])[0]})
    return cases, mode


# ----------------------------------------------------------------------------- main
def analyze(model: dict) -> dict:
    kind = "circ" if model.get("shape", "rect") in ("circ", "circular", "round") else "rect"
    fc = num(model.get("fc"), "f'c", 2500, 15000, default=4000)
    fy = num(model.get("fy"), "fy", 40, 80, default=60)
    fyt = min(100.0, num(model.get("fyt"), "fyt", 40, 100, default=60))
    lam = num(model.get("lambda"), "Lightweight factor λ", 0.75, 1.0, default=1.0)
    wc = num(model.get("wc"), "Concrete unit weight", 90, 160, default=145)
    cover = num(model.get("cover"), "Clear cover to ties", 0.75, 6, default=1.5)
    agg = num(model.get("agg"), "Maximum aggregate size", 0.25, 3, default=0.75)
    tsz, tdb, tab = _bar(model.get("tie_size", "#3"), "Ties")
    bsz, db, Ab = _bar(model.get("bar_size", "#8"), "Longitudinal bars")
    s_tie = num(model.get("tie_spacing"), "Tie spacing or spiral pitch", 0, 48, default=0)
    spiral = kind == "circ" and model.get("transverse", "ties") == "spiral"
    edge = cover + tdb + db / 2               # face to bar centre

    if kind == "rect":
        b = num(model.get("b"), "Width b", 6, 240, default=18)
        h = num(model.get("h"), "Depth h", 6, 240, default=18)
        nx = int(num(model.get("nx"), "Bars along each b face", 2, 40, default=3))
        ny = int(num(model.get("ny"), "Bars along each h face", 2, 40, default=3))
        if min(b, h) - 2 * edge <= db:
            raise DesignError("Cover, tie and bar sizes leave no room for the bars.")
        bars = rect_bars(b, h, nx, ny, edge, Ab)
        sec = make_section("rect", fc, fy, bars, b=b, h=h)
        alt = None
        nbars = len(bars)
        clr = [((b - 2 * edge) / (nx - 1) - db), ((h - 2 * edge) / (ny - 1) - db)]
        least = min(b, h)
        hx, hy = h, b                         # section depth for bending about x, about y
        desc = f"{b:g} × {h:g} in, {nbars} {bsz}"
    else:
        D = num(model.get("D"), "Diameter", 8, 240, default=20)
        nbars = int(num(model.get("n_bars"), "Number of bars", 3, 80, default=8))
        Rb = D / 2 - edge
        if Rb <= db:
            raise DesignError("Cover, tie and bar sizes leave no room for the bars.")
        bars = circ_bars(Rb, nbars, Ab)
        sec = make_section("circ", fc, fy, bars, D=D)
        alt = make_section("circ", fc, fy, circ_bars(Rb, nbars, Ab, math.pi / nbars), D=D)
        clr = [2 * Rb * math.sin(math.pi / nbars) - db]
        least = D
        hx = hy = D
        b = h = D
        desc = f"{D:g} in dia., {nbars} {bsz}, {'spiral' if spiral else 'ties'}"
    Ag, Ast = sec["Ag"], sec["Ast"]
    lim = axial_limits(sec, spiral)
    Ec = 33 * wc ** 1.5 * math.sqrt(fc) / 1000
    ety = fy / ES

    def cap(P, Mx, My):
        r = ray_capacity(sec, P, Mx, My, spiral)
        if alt is not None and math.hypot(Mx, My) > 0:
            r2 = ray_capacity(alt, P, Mx, My, spiral)
            if r2["ratio"] > r["ratio"]:
                r = r2
        return r

    stp = Steps()
    checks, lims, notes, warns = [], [], [], []
    stp.head("Section")
    stp.add("Ag", Ag, "in²", f"{b:g} × {h:g}" if kind == "rect" else f"π × {b:g}² / 4")
    stp.add("Ast", Ast, "in²", f"{nbars} {bsz} × {Ab:g}")
    stp.add("ρg", Ast / Ag, "", "Ast / Ag", "ACI 10.6.1.1")
    stp.add("β1", sec["b1"], "", "", "ACI 22.2.2.4.3")
    stp.add("Bar centre from face", edge, "in", f"{cover:g} + {tdb:g} + {db:g}/2")
    stp.head("Axial strength")
    stp.add("Po", lim["Po"], "kip", f"0.85 × {fc / 1000:g} × ({Ag:.1f} − {Ast:.2f}) + {fy:g} × {Ast:.2f}", "ACI 22.4.2.2")
    stp.add("Pn,max", lim["Pn_max"], "kip", f"{lim['k']:.2f} Po ({'spiral' if spiral else 'ties'})", "ACI Table 22.4.2.1")
    stp.add("φPn,max", lim["phiPn_max"], "kip", f"φ = {lim['phi_c']:.2f}", "ACI Table 21.2.2")

    # ---------------- slenderness
    axes = {}
    beta_in = model.get("beta_dns")
    beta_user = None if beta_in in (None, "") else num(beta_in, "βdns", 0, 1)
    stp.head("Slenderness (nonsway)")
    for ax, hh, Ig in (("x", hx, sec["Igx"]), ("y", hy, sec["Igy"])):
        lu = num(model.get(f"lu_{ax}"), f"Unbraced length lu ({ax})", 0, 200, default=12) * 12
        k = num(model.get(f"k_{ax}"), f"Effective length factor k ({ax})", 0.5, 1.0, default=1.0)
        m12 = num(model.get(f"m1m2_{ax}"), f"M1/M2 ({ax})", -1, 1, default=-1.0)
        r = math.sqrt(Ig / Ag)
        klr = k * lu / r
        klr_lim = min(40.0, 34 + 12 * m12)
        slender = klr > klr_lim + 1e-9
        axes[ax] = {"lu": lu / 12, "k": k, "m1m2": m12, "r": r, "klr": klr, "klr_limit": klr_lim, "slender": slender, "h": hh, "Ig": Ig,
                    "EcIg": Ec * Ig, "klu": k * lu, "Cm": 0.6 - 0.4 * m12}
        stp.add(f"k lu / r, about {ax}", klr, "", f"{k:g} × {lu:g} / {r:.2f}; r = √(Ig/Ag)", "ACI 6.2.5.2")
        stp.add(f"Limit to neglect slenderness, about {ax}", klr_lim, "", f"min(34 + 12 × ({m12:g}), 40): " + ("slenderness considered" if slender else "neglected"), "ACI 6.2.5.1")
        if klr > 100:
            warns.append(f"k lu / r about {ax} is {klr:.0f}, above 100: the moment magnifier is outside its usual range, use a second-order analysis (ACI 6.7 or 6.8).")

    cases, mode = _load_cases(model)

    def mag(ax, Pu, M, sustained):
        a = axes[ax]
        if not a["slender"] or Pu <= 0:
            return None
        if beta_user is not None:
            bd = beta_user
        elif sustained is not None:
            bd = min(1.0, max(0.0, sustained / Pu))
        else:
            bd = 0.6
        return {**magnifier(Pu, M, a["h"], a["klu"], a["EcIg"], bd, a["m1m2"]), "beta_dns": bd}

    rows = []
    for cs in cases:
        Pu, Mx, My = cs["Pu"], abs(cs["Mux"]), abs(cs["Muy"])
        mgx, mgy = mag("x", Pu, Mx, cs["sustained"]), mag("y", Pu, My, cs["sustained"])
        unstable = any(m is not None and m["delta"] is None for m in (mgx, mgy))
        row = {"name": cs["name"], "ref": cs.get("ref", ""), "Pu": Pu, "Mux": cs["Mux"], "Muy": cs["Muy"], "unstable": unstable,
               "Pc_x": mgx["Pc"] if mgx else None, "Pc_y": mgy["Pc"] if mgy else None,
               "beta_dns": (mgx or mgy or {}).get("beta_dns")}
        if unstable:
            row.update(ratio=99.0, delta_x=None, delta_y=None, Mcx=None, Mcy=None, phi=lim["phi_c"], phiPn=0.0, phiMnx=0.0, phiMny=0.0,
                       c=None, theta=None, eps_t=None, axial_cap=False, min_x=False, min_y=False)
            rows.append(row)
            continue
        # M2,min is applied about one axis at a time (R6.6.4.5.4): each variant carries the
        # minimum about one axis and the magnified first-order moment about the other
        with_x = (mgx["Mc"], mgx["delta"], mgx["min_governs"]) if mgx else (Mx, 1.0, False)
        with_y = (mgy["Mc"], mgy["delta"], mgy["min_governs"]) if mgy else (My, 1.0, False)
        plain_x = (mgx["Mc_plain"], mgx["delta_plain"], False) if mgx else (Mx, 1.0, False)
        plain_y = (mgy["Mc_plain"], mgy["delta_plain"], False) if mgy else (My, 1.0, False)
        variants = [(with_x, plain_y), (plain_x, with_y)]
        best = None
        seen = set()
        for vx, vy in variants:
            key = (round(vx[0], 9), round(vy[0], 9))
            if key in seen:
                continue
            seen.add(key)
            r = cap(Pu, vx[0], vy[0])
            if best is None or r["ratio"] > best[0]["ratio"]:
                best = (r, vx, vy)
        r, vx, vy = best
        row.update(ratio=r["ratio"], delta_x=vx[1], delta_y=vy[1], Mcx=vx[0], Mcy=vy[0], min_x=vx[2], min_y=vy[2],
                   phi=r["phi"], phiPn=r["phiPn"], phiMnx=r["phiMnx"], phiMny=r["phiMny"], c=r["c"], theta=r["theta"],
                   eps_t=r["eps_t"], axial_cap=r["axial_cap"])
        rows.append(row)

    gov = max(rows, key=lambda r: r["ratio"])
    gi = rows.index(gov)
    Pmax = max(r["Pu"] for r in rows)
    checks.append(check("Axial load and bending (P-M-M)", gov["ratio"], 1.0, "ACI 318-19 22.4, 10.5", "",
                        f"{gov['name']}: capacity ratio along the load ray" if not gov["unstable"] else f"{gov['name']}: Pu ≥ 0.75 Pc"))
    if Pmax > 0:
        pm = max(rows, key=lambda r: r["Pu"])
        checks.append(check("Maximum axial compression", Pmax, lim["phiPn_max"], "ACI 22.4.2.1", "kip", pm["name"]))
    for ax in ("x", "y"):
        a = axes[ax]
        if not a["slender"]:
            continue
        sl = [r for r in rows if r[f"Pc_{ax}"]]
        if not sl:
            continue
        w = max(sl, key=lambda r: r["Pu"] / r[f"Pc_{ax}"])
        checks.append(check(f"Stability, about {ax}", w["Pu"], 0.75 * w[f"Pc_{ax}"], "ACI 6.6.4.5.2", "kip", f"{w['name']}: Pu < 0.75 Pc"))
        dl = [r for r in sl if r[f"delta_{ax}"] is not None]
        if dl:
            dm = max(dl, key=lambda r: r[f"delta_{ax}"])
            lims.append(limit(f"Second-order moment, about {ax}", dm[f"delta_{ax}"], 1.4, "ACI 6.2.5.3", "", "max", f"{dm['name']}: δ ≤ 1.4"))
            if dm[f"delta_{ax}"] > 1.4:
                warns.append(f"δ about {ax} is {dm[f'delta_{ax}']:.2f}, above 1.4: revise the column or use a more rigorous second-order analysis (ACI 6.2.5.3).")

    # governing case steps
    g = gov
    stp.head(f"Governing case: {g['name']}")
    stp.add("Pu", g["Pu"], "kip")
    for ax, M in (("x", abs(g["Mux"])), ("y", abs(g["Muy"]))):
        a = axes[ax]
        stp.add(f"Mu{ax}", M, "k-ft", "first-order")
        if a["slender"] and g["Pu"] > 0 and not g["unstable"]:
            m = mag(ax, g["Pu"], M, cases[gi]["sustained"])
            stp.add(f"M2,min about {ax}", m["M2min"], "k-ft", f"Pu (0.6 + 0.03 × {a['h']:g}) / 12", "ACI 6.6.4.5.4")
            stp.add(f"(EI)eff about {ax}", m["EI"], "k-in²", f"0.4 Ec Ig / (1 + βdns); Ec = {Ec:.0f} ksi, Ig = {a['Ig']:.0f} in⁴, βdns = {m['beta_dns']:.2f}", "ACI 6.6.4.4.4")
            stp.add(f"Pc about {ax}", m["Pc"], "kip", f"π² (EI)eff / ({a['klu']:g})²", "ACI 6.6.4.4.2")
            used = g[f"delta_{ax}"]
            cm = 1.0 if g[f"min_{ax}"] else a["Cm"]
            stp.add(f"Cm about {ax}", cm, "", "1.0, M2,min governs" if g[f"min_{ax}"] else f"0.6 − 0.4 × ({a['m1m2']:g})", "ACI 6.6.4.5.3")
            stp.add(f"δ about {ax}", used, "", f"Cm / (1 − Pu / 0.75 Pc) ≥ 1", "ACI 6.6.4.5.2")
            stp.add(f"Mc{ax}", g[f"Mc{ax}"], "k-ft", "δ M2", "ACI 6.6.4.5.1")
    if not g["unstable"] and g["c"]:
        stp.add("Neutral axis angle", g["theta"], "°", "from the x axis; solved so the resultant is parallel to the load")
        stp.add("c", g["c"], "in", "strain compatibility, εcu = 0.003", "ACI 22.2.2")
        stp.add("εt", g["eps_t"], "", f"extreme tension bar; εty = {ety:.5f}", "ACI 21.2.2")
        stp.add("φ", g["phi"], "", "", "ACI Table 21.2.2")
        stp.add("φPn", g["phiPn"], "kip", "φPn,max governs" if g["axial_cap"] else "at the load eccentricity")
        stp.add("φMnx", g["phiMnx"], "k-ft")
        stp.add("φMny", g["phiMny"], "k-ft")
        stp.add("Capacity ratio", g["ratio"], "", "load / design strength along the ray")

    # ---------------- detailing
    lims.append(limit("Longitudinal steel ratio, minimum", Ast / Ag * 100, 1.0, "ACI 10.6.1.1", "%", "min"))
    lims.append(limit("Longitudinal steel ratio, maximum", Ast / Ag * 100, 8.0, "ACI 10.6.1.1", "%", "max", "keep below about 4% where bars are lap spliced"))
    lims.append(limit("Number of bars", nbars, 6 if spiral else 4, "ACI 10.7.3.1", "", "min", "6 within spirals, 4 within rectangular or circular ties"))
    s_min = max(1.5, 1.5 * db, 4 / 3 * agg)
    lims.append(limit("Clear spacing of bars", min(clr), s_min, "ACI 25.2.3", "in", "min", "max(1.5 in, 1.5 db, 4/3 dagg)"))
    tmin = "#4" if db > 1.3 else "#3"
    lims.append(limit("Tie or spiral bar diameter", tdb, BARS[tmin][0], "ACI 25.7.2.2, 25.7.3.2", "in", "min", f"{tmin} minimum for {bsz} bars"))
    spiral_out = None
    if spiral:
        if s_tie > 0:
            lims.append(limit("Spiral clear pitch, minimum", s_tie - tdb, max(1.0, 4 / 3 * agg), "ACI 25.7.3.1", "in", "min"))
            lims.append(limit("Spiral clear pitch, maximum", s_tie - tdb, 3.0, "ACI 25.7.3.1", "in", "max"))
            Dc = b - 2 * cover
            Ach = math.pi * Dc * Dc / 4
            rho_s = tab * math.pi * (Dc - tdb) / (Ach * s_tie)
            rho_min = 0.45 * (Ag / Ach - 1) * fc / (fyt * 1000)
            lims.append(limit("Spiral volumetric ratio ρs", rho_s * 100, rho_min * 100, "ACI 25.7.3.3", "%", "min", "0.45 (Ag/Ach − 1) f'c / fyt"))
            spiral_out = {"rho_s": rho_s, "rho_min": rho_min, "Dc": Dc}
    else:
        s_max = min(16 * db, 48 * tdb, least)
        if s_tie > 0:
            lims.append(limit("Tie spacing", s_tie, s_max, "ACI 25.7.2.1", "in", "max", f"min(16 db = {16 * db:.1f}, 48 tie db = {48 * tdb:.1f}, least dimension = {least:g})"))
        else:
            notes.append(f"Maximum tie spacing: {s_max:.1f} in = min(16 db, 48 tie db, least dimension) (ACI 25.7.2.1).")
        if kind == "rect" and max(clr) > 6.0 or (kind == "rect" and (nx > 2 or ny > 2)):
            notes.append("Ties must support every corner bar and every alternate bar, and no unsupported bar may be more than 6 in clear from a supported one: add crossties or inner ties to intermediate bars as needed (ACI 25.7.2.3).")

    # ---------------- shear (optional)
    shear = {}
    sq = math.sqrt(fc)
    Nu = min(r["Pu"] for r in rows) * 1000          # lb, least compression is critical
    for ax, bw, hh, As_t in (("y", b, h, (nx * Ab if kind == "rect" else Ast / 2)), ("x", h, b, (ny * Ab if kind == "rect" else Ast / 2))):
        Vu = abs(num(model.get(f"Vu_{ax}"), f"Vu ({ax})", default=0.0) if model.get(f"Vu_{ax}") not in (None, "") else 0.0)
        if Vu <= 0:
            continue
        d = 0.8 * b if kind == "circ" else hh - edge
        rho_w = As_t / (bw * d)
        Av = 2 * tab
        nterm = min(Nu / (6 * Ag), 0.05 * fc)
        Av_min_s = max(0.75 * sq, 50.0) * bw / (fyt * 1000)
        has = s_tie > 0
        meets = has and Av / s_tie >= Av_min_s
        if meets:
            vc = max(2 * lam * sq + nterm, 8 * lam * rho_w ** (1 / 3) * sq + nterm)
            txt = "max(2λ√f'c, 8λ ρw^⅓ √f'c) + Nu/6Ag"
        else:
            ls = min(1.0, math.sqrt(2 / (1 + d / 10)))
            vc = 8 * ls * lam * rho_w ** (1 / 3) * sq + nterm
            txt = f"8 λs λ ρw^⅓ √f'c + Nu/6Ag, λs = {ls:.2f} (Av < Av,min)"
        Vc = min(5 * lam * sq, max(0.0, vc)) * bw * d / 1000
        fyt_v = min(fyt, 60.0)
        Vs = min(Av * fyt_v * d / s_tie, 8 * sq * bw * d / 1000) if has else 0.0
        phiVn = 0.75 * (Vc + Vs)
        stp.head(f"Shear along {ax}")
        stp.add("Nu", Nu / 1000, "kip", "smallest factored axial load of the cases")
        stp.add("d", d, "in", "0.8 D" if kind == "circ" else "depth to the far layer of bars", "ACI 22.5.2")
        stp.add("Vc", Vc, "kip", txt, "ACI Table 22.5.5.1")
        if has:
            stp.add("Vs", Vs, "kip", f"Av fyt d / s, Av = {Av:.2f} in² (two legs)", "ACI 22.5.8.5")
        checks.append(check(f"Shear along {ax}", Vu, phiVn, "ACI 318-19 22.5", "kip", "φ (Vc + Vs), φ = 0.75"))
        if Vu > 0.5 * 0.75 * Vc and has:
            lims.append(limit(f"Minimum shear reinforcement, along {ax}", Av / s_tie * 12, Av_min_s * 12, "ACI 10.6.2", "in²/ft", "min", "required where Vu > 0.5 φVc"))
        shear[ax] = {"Vu": Vu, "Vc": Vc, "Vs": Vs, "phiVn": phiVn, "d": d}

    # ---------------- diagrams
    dx, dy = diagram(sec, 0.0, spiral), diagram(sec, math.pi / 2, spiral)
    if alt is not None:
        # show the bar orientation with the smaller pure-bending strength
        ax_, ay_ = diagram(alt, 0.0, spiral), diagram(alt, math.pi / 2, spiral)
        pb = lambda d: next(c["phiMn"] for c in d["control"] if c["name"] == "Pure bending")
        dx = ax_ if pb(ax_) < pb(dx) else dx
        dy = ay_ if pb(ay_) < pb(dy) else dy
    biax = (not gov["unstable"]) and (gov["Mcx"] or 0) > 1e-6 and (gov["Mcy"] or 0) > 1e-6
    cont = None
    if biax and -0.9 * lim["Pnt"] < gov["Pu"] < lim["phiPn_max"]:
        cont = {"Pu": gov["Pu"], "pts": contour(sec, gov["Pu"], spiral), "Mcx": gov["Mcx"], "Mcy": gov["Mcy"]}

    notes = ["Strength design per ACI 318-19. Capacity comes from strain compatibility with εcu = 0.003, the rectangular stress block and elastic-plastic steel; the concrete displaced by bars inside the stress block is deducted.",
             ("Biaxial bending is solved directly by rotating the neutral axis until the resisting moment has the same direction as the applied moment; no load-contour approximation is used. "
              "The capacity ratio is the load divided by the design strength at the same eccentricities."),
             "Slenderness uses the nonsway (braced) moment magnifier of ACI 6.6.4.5 with (EI)eff = 0.4 Ec Ig / (1 + βdns). The minimum moment M2,min is applied about one axis at a time. Sway frames (6.6.4.6) are not covered: use a second-order analysis for columns that are not braced against sidesway.",
             ("βdns is the factored sustained (dead) axial load divided by the factored axial load of each combination." if mode == "service" and beta_user is None
              else f"βdns = {beta_user if beta_user is not None else 0.6:g} is used for every case."),
             "Column self weight is not added: include it in the loads. Moment signs are ignored because the bar layouts are symmetric.",
             "Not checked: sway magnification, seismic detailing (Chapter 18), lap splices and development of the bars, tie hooks and arrangement, joint shear, and bearing or load transfer at the base."] + notes
    if kind == "circ":
        notes.append("For the circular section the bars are checked in two positions (a bar on the bending axis, and turned half a bar spacing) and the lower strength is used.")
    if shear:
        notes.append("Shear uses the smallest factored axial load with Table 22.5.5.1 and two tie legs; for a circular section d = 0.8 D and ρw is based on half the bars. Enter the largest factored shear in each direction.")
    notes += warns

    allc = checks + lims
    out = {
        "ok": all(c["ok"] for c in allc), "dcr": max(c["dcr"] for c in checks), "governing": max(checks, key=lambda c: c["dcr"])["name"],
        "governing_case": gov["name"], "checks": checks, "limits": lims, "warnings": warns,
        "section": {"kind": kind, "b": b, "h": h, "D": b if kind == "circ" else None, "Ag": Ag, "Ast": Ast, "rho": Ast / Ag, "cover": cover, "tie_db": tdb, "bar_db": db,
                    "bar_size": bsz, "tie_size": tsz, "n_bars": nbars, "bars": [[x, y] for x, y, _ in bars], "edge": edge, "spiral": spiral,
                    "desc": desc, "clear_spacing": min(clr), "Igx": sec["Igx"], "Igy": sec["Igy"], "tie_spacing": s_tie, "plf": Ag / 144 * wc},
        "axial": {**lim, "Ec": Ec, "beta1": sec["b1"]},
        "slenderness": {ax: {k: v for k, v in a.items() if k not in ("EcIg",)} for ax, a in axes.items()},
        "cases": [{k: v for k, v in r.items()} for r in rows], "load_mode": mode,
        "diagram": {"x": {k: dx[k] for k in ("nominal", "design", "control")}, "y": {k: dy[k] for k in ("nominal", "design", "control")}},
        "contour": cont, "shear": shear, "spiral": spiral_out, "steps": stp.list(), "notes": notes,
    }
    return out
