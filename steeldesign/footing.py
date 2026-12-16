"""Reinforced concrete shallow foundations: isolated spread footing and continuous wall
footing. ACI 318-19 strength design with ASCE 7-22 load combinations (allowable stress
combinations for soil bearing and stability, strength combinations for the concrete).

Axes (plan): X along the footing length, Z along the footing width, origin at the centre
of the footing. A positive Mz moves the soil resultant toward +X and a positive Mx moves it
toward +Z (so Mz bends the footing along its length and Mx along its width). Shears Vx, Vz
act at the top of the pedestal (or the top of the footing when there is no pedestal) and
add V·(pedestal height + footing thickness) to the moment at the base.

Soil pressure is found for a rigid footing on a compression-only (no tension) linear
subgrade: when the resultant leaves the kern the contact zone is solved iteratively, for
uniaxial or biaxial eccentricity.

Spread footing model = {
  "length": 8.0, "width": 8.0,          # plan dimensions X, Z (ft)
  "thickness": 20,                      # in
  "col_type": "concrete" | "steel",     # steel: column on a base plate (ACI 13.2.7.1)
  "col_shape": "rect" | "round", "col_x": 18, "col_z": 18, "col_dia": 18,   # in
  "plate_x": 20, "plate_z": 20,         # base plate (in), steel columns only
  "offset_x": 0, "offset_z": 0,         # column centre from footing centre (in)
  "ped_height": 0,                      # pedestal height above the footing (in)
  "fc": 4000, "fy": 60000, "lam": 1.0, "cover": 3.0,
  "bars_x": {"size": "#6", "n": 9},     # bottom bars running along X
  "bars_z": {"size": "#6", "n": 9},     # bottom bars running along Z
  "bottom_layer": "x",                  # which set is the lower layer
  "top_x": {"size": "#5", "n": 0}, "top_z": {...},      # optional top bars
  "qa": 3000, "qa_net": false,          # allowable bearing (psf); net of overburden?
  "qa_inc_depth": 0, "qa_depth_base": 1, "qa_inc_width": 0, "qa_width_base": 1, "qa_max": 0,
  "short_term": 1.0,                    # increase on qa for combinations with W or E
  "soil_depth": 1.0, "soil_density": 110, "conc_density": 150, "surcharge": 0,   # ft, pcf, pcf, psf
  "mu": 0.35, "passive": 150,           # friction coefficient, passive pressure (psf per ft of depth)
  "fs_ot": 1.5, "fs_slide": 1.5, "fs_uplift": 1.5,
  "size_effect": false,                 # apply λs (may be neglected for footings, ACI 13.2.6.2)
  "SDS": 1.0, "rho": 1.0,
  "loads": {"D": {"P": 100, "Mx": 0, "Mz": 0, "Vx": 0, "Vz": 0}, "L": {...}, ...}   # kip, kip-ft
}
"""
from __future__ import annotations

import math

import numpy as np

from . import combos as _combos
from .common import DesignError, num, check, limit, summarize, Steps

BARS = {"#3": (0.375, 0.11), "#4": (0.500, 0.20), "#5": (0.625, 0.31), "#6": (0.750, 0.44),
        "#7": (0.875, 0.60), "#8": (1.000, 0.79), "#9": (1.128, 1.00), "#10": (1.270, 1.27),
        "#11": (1.410, 1.56)}
TYPES = ["D", "L", "Lr", "S", "W", "E"]
COMPONENTS = ["P", "Mx", "Mz", "Vx", "Vz"]


# ---------------------------------------------------------------- plan geometry helpers
def _rect(x0, x1, z0, z1):
    return [(x0, z0), (x1, z0), (x1, z1), (x0, z1)]


def _clip(poly, a, b, c):
    """Part of a convex polygon where a + b·x + c·z >= 0 (Sutherland-Hodgman)."""
    out = []
    n = len(poly)
    for i in range(n):
        p, q = poly[i], poly[(i + 1) % n]
        fp = a + b * p[0] + c * p[1]
        fq = a + b * q[0] + c * q[1]
        if fp >= 0:
            out.append(p)
        if (fp >= 0) != (fq >= 0):
            t = fp / (fp - fq)
            out.append((p[0] + t * (q[0] - p[0]), p[1] + t * (q[1] - p[1])))
    return out


def _moments(poly):
    """A, ∫x, ∫z, ∫x², ∫z², ∫xz over a polygon (counter-clockwise)."""
    A = Sx = Sz = Ixx = Izz = Ixz = 0.0
    n = len(poly)
    if n < 3:
        return 0.0, 0.0, 0.0, 0.0, 0.0, 0.0
    for i in range(n):
        x0, z0 = poly[i]
        x1, z1 = poly[(i + 1) % n]
        cr = x0 * z1 - x1 * z0
        A += cr
        Sx += (x0 + x1) * cr
        Sz += (z0 + z1) * cr
        Ixx += (x0 * x0 + x0 * x1 + x1 * x1) * cr
        Izz += (z0 * z0 + z0 * z1 + z1 * z1) * cr
        Ixz += (x0 * z1 + 2 * x0 * z0 + 2 * x1 * z1 + x1 * z0) * cr
    return A / 2, Sx / 6, Sz / 6, Ixx / 12, Izz / 12, Ixz / 24


def _plane_integrals(poly, p):
    """∫q, ∫q·x, ∫q·z of q = max(0, a + b·x + c·z) over a convex polygon."""
    a, b, c = p
    A, Sx, Sz, Ixx, Izz, Ixz = _moments(_clip(poly, a, b, c))
    return (a * A + b * Sx + c * Sz, a * Sx + b * Ixx + c * Ixz, a * Sz + b * Ixz + c * Izz)


def soil_pressure(L, B, N, ex, ez):
    """Pressure plane q = max(0, a + b·x + c·z) under a rigid L × B footing carrying a
    vertical load N at eccentricities ex, ez from the centre (compression-only soil).

    Returns {"p": (a, b, c), "qmax", "qmin", "corners", "contact": polygon, "ratio": contact
    area / footing area, "full": bool} or None when there is no equilibrium (N <= 0 or the
    resultant is on or outside the footing edge).
    """
    if N <= 0 or abs(ex) >= L / 2 * (1 - 1e-9) or abs(ez) >= B / 2 * (1 - 1e-9):
        return None
    rect = _rect(-L / 2, L / 2, -B / 2, B / 2)
    p = np.array([N / (L * B), 12 * N * ex / (B * L ** 3), 12 * N * ez / (L * B ** 3)])
    corners = lambda q: [q[0] + q[1] * x + q[2] * z for x, z in rect]          # noqa: E731
    full = min(corners(p)) >= -1e-12 * N / (L * B)
    if not full:
        rhs = np.array([N, N * ex, N * ez])
        scale = np.array([N, N * L, N * B])

        def resid(q):
            return (np.array(_plane_integrals(rect, q)) - rhs) / scale

        r = resid(p)
        ok = False
        for _ in range(200):
            if np.linalg.norm(r) < 1e-11:
                ok = True
                break
            A, Sx, Sz, Ixx, Izz, Ixz = _moments(_clip(rect, *p))
            M = np.array([[A, Sx, Sz], [Sx, Ixx, Ixz], [Sz, Ixz, Izz]])
            try:
                step = np.linalg.solve(M, rhs) - p          # Newton step (M is the exact Jacobian)
            except np.linalg.LinAlgError:
                break
            t = 1.0
            while t > 1e-6:
                q = p + t * step
                rq = resid(q)
                if np.linalg.norm(rq) < np.linalg.norm(r) and max(corners(q)) > 0:
                    break
                t /= 2
            else:
                break
            p, r = q, rq
        if not ok and np.linalg.norm(r) > 1e-7:
            return None
    cs = corners(p)
    contact = _clip(rect, *p)
    return {"p": tuple(float(v) for v in p), "qmax": float(max(cs)), "qmin": float(min(cs)),
            "corners": [float(max(0.0, v)) for v in cs], "contact": [(float(x), float(z)) for x, z in contact],
            "ratio": float(_moments(contact)[0] / (L * B)), "full": bool(full)}


def _net(g, p, w, x0, x1, z0, z1):
    """Net upward force and its first moments over a rectangle of the footing:
    soil pressure minus the uniform downward weight w (footing, soil, surcharge)."""
    L, B = g["L"], g["B"]
    x0, x1 = max(x0, -L / 2), min(x1, L / 2)
    z0, z1 = max(z0, -B / 2), min(z1, B / 2)
    if x1 <= x0 or z1 <= z0:
        return 0.0, 0.0, 0.0
    F, Fx, Fz = _plane_integrals(_rect(x0, x1, z0, z1), p)
    A = (x1 - x0) * (z1 - z0)
    return F - w * A, Fx - w * A * (x0 + x1) / 2, Fz - w * A * (z0 + z1) / 2


# ---------------------------------------------------------------- concrete section helpers
def bar(size):
    if size not in BARS:
        raise DesignError(f"Unknown bar size {size!r}. Use #3 to #11.")
    return BARS[size]


def beta1(fc):
    return min(0.85, max(0.65, 0.85 - 0.05 * (fc - 4000) / 1000))


def flexure(As, b, d, fc, fy):
    """Singly reinforced rectangular section. As in², b, d in, fc, fy psi. Moments in kip-in."""
    if As <= 0 or d <= 0:
        return {"a": 0.0, "c": 0.0, "et": 0.0, "phi": 0.9, "Mn": 0.0, "phiMn": 0.0}
    a = As * fy / (0.85 * fc * b)
    c = a / beta1(fc)
    et = 0.003 * (d - c) / c
    ety = fy / 29.0e6
    if et >= ety + 0.003:                                  # Table 21.2.2
        phi = 0.90
    elif et <= ety:
        phi = 0.65
    else:
        phi = 0.65 + 0.25 * (et - ety) / 0.003
    Mn = As * fy * (d - a / 2) / 1000
    return {"a": a, "c": c, "et": et, "phi": phi, "Mn": Mn, "phiMn": phi * Mn}


def as_required(Mu, b, d, fc, fy, phi=0.9):
    """Steel area (in²) for a factored moment Mu (kip-in). None if the section is too small."""
    if Mu <= 0:
        return 0.0
    Rn = Mu * 1000 / (phi * b * d * d)
    k = 1 - 2 * Rn / (0.85 * fc)
    if k < 0:
        return None
    return 0.85 * fc * b * d / fy * (1 - math.sqrt(k))


def as_min_ratio(fy):
    """Minimum flexural / shrinkage and temperature steel ratio on the gross area
    (ACI 318-19 7.6.1.1, 8.6.1.1, 24.4.3.2)."""
    return 0.0018


def lambda_s(d):
    """Size effect factor, ACI 318-19 Eq. 22.5.5.1.3."""
    return min(1.0, math.sqrt(2 / (1 + d / 10)))


def vc_one_way(fc, bw, d, rho_w, lam=1.0, size_effect=True):
    """Vc (kip) of a member without shear reinforcement, ACI 318-19 Table 22.5.5.1 (c) with
    Nu = 0: Vc = 8·λs·λ·ρw^(1/3)·√f'c·bw·d ≤ 5·λ·√f'c·bw·d (22.5.5.1.1)."""
    ls = lambda_s(d) if size_effect else 1.0
    root = min(math.sqrt(fc), 100.0)                         # 22.5.3.1
    vc = 8 * ls * lam * max(rho_w, 0.0) ** (1 / 3) * root
    return min(vc, 5 * lam * root) * bw * d / 1000


def vc_two_way(fc, d, bo, beta, alpha_s, lam=1.0, size_effect=True):
    """vc (psi) and the three expressions of ACI 318-19 Table 22.6.5.2."""
    ls = lambda_s(d) if size_effect else 1.0
    root = min(math.sqrt(fc), 100.0)
    exprs = {"a": 4.0, "b": 2 + 4 / beta, "c": 2 + alpha_s * d / bo}
    key = min(exprs, key=exprs.get)
    return {"vc": exprs[key] * ls * lam * root, "exprs": exprs, "governs": key, "lambda_s": ls}


def development_length(size, fc, fy, cover, spacing, lam=1.0, top=False, epoxy=False):
    """Tension development length (in) of a straight deformed bar, ACI 318-19 Eq. 25.4.2.4a
    (detailed equation, Ktr = 0)."""
    db, _ = bar(size)
    cb = min(cover + db / 2, spacing / 2)
    conf = min(2.5, cb / db)
    psi_t = 1.3 if top else 1.0
    psi_e = 1.0 if not epoxy else (1.5 if (cover < 3 * db or spacing - db < 6 * db) else 1.2)
    psi_s = 0.8 if db <= 0.75 else 1.0
    psi_g = 1.0 if fy <= 60000 else (1.15 if fy <= 80000 else 1.3)
    te = min(psi_t * psi_e, 1.7)
    ld = 3 / 40 * fy / (lam * min(math.sqrt(fc), 100.0)) * te * psi_s * psi_g / conf * db
    return {"ld": max(ld, 12.0), "cb": cb, "conf": conf, "psi_s": psi_s, "psi_g": psi_g, "psi_t": psi_t,
            "psi_e": psi_e}


def hook_development(size, fc, fy, side_cover, spacing, lam=1.0):
    """Development length (in) of a standard hook in tension, ACI 318-19 Eq. 25.4.3.1a, without
    confining reinforcement: ldh = fy·ψe·ψr·ψo·ψc / (55·λ·√f'c) · db^1.5 ≥ 8db, 6 in."""
    db, _ = bar(size)
    psi_r = 1.0 if spacing >= 6 * db else 1.6
    psi_o = 1.0 if side_cover >= 6 * db else 1.25
    psi_c = fc / 15000 + 0.6 if fc < 6000 else 1.0
    ldh = fy * psi_r * psi_o * psi_c / (55 * lam * min(math.sqrt(fc), 100.0)) * db ** 1.5
    return {"ld": max(ldh, 8 * db, 6.0), "psi_r": psi_r, "psi_o": psi_o, "psi_c": psi_c}


def punching_section(L, B, xc, zc, hx, hz, d, drop=()):
    """Critical section for two-way shear at d/2 from the loaded area (ACI 22.6.4.1), cut
    off at the footing edges. Sides named in drop are left out and the adjoining sides run to
    that footing edge (the edge and corner sections that can have a smaller bo).
    Plan dimensions in ft, d in inches. Section properties in inches."""
    e = d / 24.0
    xa, xb, za, zb = xc - hx - e, xc + hx + e, zc - hz - e, zc + hz + e
    if "x-" in drop:
        xa = -L / 2
    if "x+" in drop:
        xb = L / 2
    if "z-" in drop:
        za = -B / 2
    if "z+" in drop:
        zb = B / 2
    tol = 1e-9
    sides = {"x-": xa > -L / 2 + tol, "x+": xb < L / 2 - tol, "z-": za > -B / 2 + tol, "z+": zb < B / 2 - tol}
    xa, xb, za, zb = max(xa, -L / 2), min(xb, L / 2), max(za, -B / 2), min(zb, B / 2)
    segs = []                                               # (x0, z0, x1, z1) in ft
    if sides["x-"]:
        segs.append((xa, za, xa, zb))
    if sides["x+"]:
        segs.append((xb, za, xb, zb))
    if sides["z-"]:
        segs.append((xa, za, xb, za))
    if sides["z+"]:
        segs.append((xa, zb, xb, zb))
    n = len(segs)
    if n < 2:
        return None
    lens = [math.hypot(s[2] - s[0], s[3] - s[1]) * 12 for s in segs]
    bo = sum(lens)
    xbar = sum(l * (s[0] + s[2]) / 2 for l, s in zip(lens, segs)) / bo
    zbar = sum(l * (s[1] + s[3]) / 2 for l, s in zip(lens, segs)) / bo
    Jz = Jx = 0.0                                           # Jz: shear varies along x; Jx: along z
    for l, s in zip(lens, segs):
        xm, zm = (s[0] + s[2]) / 2, (s[1] + s[3]) / 2
        along_x = abs(s[2] - s[0]) > abs(s[3] - s[1])
        ax, az = (xm - xbar) * 12, (zm - zbar) * 12
        if along_x:
            Jz += d * l ** 3 / 12 + l * d ** 3 / 12 + d * l * ax ** 2
            Jx += d * l * az ** 2
        else:
            Jz += d * l * ax ** 2
            Jx += d * l ** 3 / 12 + l * d ** 3 / 12 + d * l * az ** 2
    if n == 4:
        alpha, kind = 40, "interior"
    elif n == 3:
        alpha, kind = 30, "edge"
    else:
        alpha, kind = 20, "corner" if (sides["x-"] or sides["x+"]) and (sides["z-"] or sides["z+"]) else "strip"
    b1, b2 = (xb - xa) * 12, (zb - za) * 12
    return {"rect": (xa, xb, za, zb), "sides": sides, "segs": segs, "bo": bo, "xbar": xbar, "zbar": zbar,
            "Jz": Jz, "Jx": Jx, "alpha_s": alpha, "kind": kind, "b1": b1, "b2": b2,
            "gamma_v_z": 1 - 1 / (1 + (2 / 3) * math.sqrt(b1 / b2)),      # moment that varies shear along x
            "gamma_v_x": 1 - 1 / (1 + (2 / 3) * math.sqrt(b2 / b1))}


def punching_sections(L, B, xc, zc, hx, hz, d):
    """The section at d/2 plus the edge and corner sections formed by running to a footing edge."""
    out, seen = [], set()
    drops = [(), ("x-",), ("x+",), ("z-",), ("z+",), ("x-", "z-"), ("x-", "z+"), ("x+", "z-"), ("x+", "z+")]
    for dr in drops:
        ps = punching_section(L, B, xc, zc, hx, hz, d, dr)
        if ps is None or (dr and ps["kind"] == "strip"):
            continue
        key = tuple(round(v, 6) for v in ps["rect"])
        if key not in seen:
            seen.add(key)
            out.append(ps)
    if len(out) > 1:                          # keep the d/2 section and the shortest alternative, if shorter
        alt = min(out[1:], key=lambda q: q["bo"])
        out = out[:1] + ([alt] if alt["bo"] < out[0]["bo"] - 1e-6 else [])
    return out


def _fs(name, fs, fs_min, ref, note=""):
    fs = min(float(fs), 999.0)
    dcr = fs_min / fs if fs > 0 else 99.0
    return {"name": name, "demand": round(fs, 3), "capacity": round(fs_min, 3), "unit": "FS",
            "dcr": round(min(dcr, 99.0), 4), "ok": fs >= fs_min - 1e-9, "ref": ref, "note": note, "kind": "min"}


# ---------------------------------------------------------------- loads and combinations
def _loads(m, keys=COMPONENTS):
    raw = m.get("loads") or {}
    out = {}
    for t in TYPES:
        ld = raw.get(t) or {}
        row = {k: num(ld.get(k), f"{t} load {k}", -1e6, 1e6, default=0) if ld.get(k) not in (None, "") else 0.0
               for k in COMPONENTS}
        for k in COMPONENTS:
            if k not in keys:
                row[k] = 0.0
        if any(abs(v) > 1e-12 for v in row.values()):
            out[t] = row
    return out


def _combo_sets(g):
    present = set(g["loads"]) | {"D"}
    if g["sur"] > 0:
        present.add("L")
    st = {"SDS": g["SDS"], "rho": g["rho"], "seismic_factor": "rho"}

    def with_reversed_wind(cs):
        out, seen = [], set()
        for c in cs:
            variants = [c["factors"]]
            if "W" in c["factors"]:
                variants.append({**c["factors"], "W": -c["factors"]["W"]})
            for f in variants:
                key = tuple(round(f.get(t, 0.0), 6) for t in _combos.LOAD_TYPES)
                if key not in seen:
                    seen.add(key)
                    out.append({"name": _combos._name(f), "ref": c["ref"], "factors": f})
        return out

    return (with_reversed_wind(_combos.service_combos(present, st, gravity_wind_only=False)),
            with_reversed_wind(_combos.strength_combos(present, st)))


def _resultant(g, f):
    """Factored loads at the underside of the footing for one combination."""
    xc, zc, hV = g["xc"], g["zc"], g["hV"]
    fD, fL = f.get("D", 0.0), f.get("L", 0.0)
    verts = [(fD * (g["Wf"] + g["Ws"]), 0.0, 0.0), (fD * g["Wped"], xc, zc), (fL * g["sur"] * g["L"] * g["B"], 0.0, 0.0)]
    Mza = Mxa = Hx = Hz = Pcol = 0.0
    for t, ld in g["loads"].items():
        ft = f.get(t, 0.0)
        if not ft:
            continue
        verts.append((ft * ld["P"], xc, zc))
        Pcol += ft * ld["P"]
        Mza += ft * (ld["Mz"] + ld["Vx"] * hV)
        Mxa += ft * (ld["Mx"] + ld["Vz"] * hV)
        Hx += ft * ld["Vx"]
        Hz += ft * ld["Vz"]
    N = sum(v[0] for v in verts)
    Mz = Mza + sum(v[0] * v[1] for v in verts)
    Mx = Mxa + sum(v[0] * v[2] for v in verts)
    return {"N": N, "Mz": Mz, "Mx": Mx, "Mz_app": Mza, "Mx_app": Mxa, "Hx": Hx, "Hz": Hz, "verts": verts,
            "Pcol": Pcol + fD * g["Wped"], "w": fD * (g["wf"] + g["ws"]) + fL * g["sur"]}


def _allowable(g, short):
    q = g["qa"] + g["qa_inc_depth"] * max(0.0, g["Df"] - g["qa_depth_base"]) \
        + g["qa_inc_width"] * max(0.0, min(g["L"], g["B_bearing"]) - g["qa_width_base"])
    if g["qa_max"] > 0:
        q = min(q, g["qa_max"])
    if short:
        q *= g["short_term"]
    if g["qa_net"]:
        q += g["gs"] * g["Df"]
    return q


def _service(g, combo):
    f = combo["factors"]
    R = _resultant(g, f)
    L, B = g["L"], g["B"]
    N = R["N"]
    short = any(abs(f.get(t, 0)) > 0 for t in ("W", "E"))
    qall = _allowable(g, short)
    row = {"name": combo["name"], "ref": combo["ref"], "N": N, "qall": qall, "short": short,
           "Hx": R["Hx"], "Hz": R["Hz"]}
    sp = None
    if N > 0:
        row["ex"], row["ez"] = R["Mz"] / N, R["Mx"] / N
        sp = soil_pressure(L, B, N, row["ex"], row["ez"])
    else:
        row["ex"] = row["ez"] = None
    if sp:
        row.update(qmax=sp["qmax"], qmin=max(sp["qmin"], 0.0), contact=sp["ratio"], full=sp["full"], stable=True)
    else:
        row.update(qmax=None, qmin=0.0, contact=0.0, full=False, stable=False)
    row["sp"] = sp
    # overturning about the toe, each direction
    for ax, Mapp, half, idx in (("x", R["Mz_app"], L / 2, 1), ("z", R["Mx_app"], B / 2, 2)):
        if ax == "z" and g["strip"]:
            row["fs_ot_z"] = None
            continue
        s = 1.0 if Mapp >= 0 else -1.0
        Mr = sum(v[0] * (half - s * v[idx]) for v in R["verts"] if v[0] > 0)
        Mo = abs(Mapp) + sum(-v[0] * (half - s * v[idx]) for v in R["verts"] if v[0] < 0)
        row["Mo_" + ax], row["Mr_" + ax] = Mo, Mr
        row["fs_ot_" + ax] = (Mr / Mo) if Mo > 1e-9 else None
    # sliding
    H = math.hypot(R["Hx"], R["Hz"])
    if H > 1e-9:
        fric = g["mu"] * max(N, 0.0)
        pas = (g["Ppx"] * abs(R["Hx"]) + g["Ppz"] * abs(R["Hz"])) / H
        row.update(H=H, friction=fric, passive=pas, fs_slide=(fric + pas) / H)
    else:
        row.update(H=0.0, friction=g["mu"] * max(N, 0.0), passive=0.0, fs_slide=None)
    up = sum(-v[0] for v in R["verts"] if v[0] < 0)
    down = sum(v[0] for v in R["verts"] if v[0] > 0)
    row.update(uplift=up, down=down, fs_uplift=(down / up) if up > 1e-9 else None)
    return row


def _strength(g, combo):
    """Factored shears and moments at the critical sections for one strength combination."""
    f = combo["factors"]
    R = _resultant(g, f)
    L, B, N = g["L"], g["B"], R["N"]
    out = {"name": combo["name"], "ref": combo["ref"], "Pu": R["Pcol"], "N": N, "stable": False}
    if N <= 0:
        return out
    sp = soil_pressure(L, B, N, R["Mz"] / N, R["Mx"] / N)
    if not sp:
        return out
    p, w = sp["p"], R["w"]
    big = 1e6
    out.update(stable=True, qmax=sp["qmax"], contact=sp["ratio"], w=w)
    xm, xp, zm, zp = g["xc"] - g["hx"], g["xc"] + g["hx"], g["zc"] - g["hz"], g["zc"] + g["hz"]
    # flexure at the face (kip-ft, + = bottom tension), one-way shear at d from the face (kip)
    F, Fx, _ = _net(g, p, w, xp, big, -big, big)
    Mxp = Fx - xp * F
    F, Fx, _ = _net(g, p, w, -big, xm, -big, big)
    Mxm = xm * F - Fx
    dx, dz = g["dx"] / 12, g["dz"] / 12
    Vxp = _net(g, p, w, xp + dx, big, -big, big)[0]
    Vxm = _net(g, p, w, -big, xm - dx, -big, big)[0]
    out.update(Mx_faces=(Mxm, Mxp), Vx_faces=(Vxm, Vxp))
    if not g["strip"]:
        F, _, Fz = _net(g, p, w, -big, big, zp, big)
        Mzp = Fz - zp * F
        F, _, Fz = _net(g, p, w, -big, big, -big, zm)
        Mzm = zm * F - Fz
        Vzp = _net(g, p, w, -big, big, zp + dz, big)[0]
        Vzm = _net(g, p, w, -big, big, -big, zm - dz)[0]
        out.update(Mz_faces=(Mzm, Mzp), Vz_faces=(Vzm, Vzp))
        alts = []
        Ft, Ftx, Ftz = _net(g, p, w, -big, big, -big, big) if g["punch_alts"] else (0, 0, 0)
        for ps in g["punch_alts"]:
            xa, xb, za, zb = ps["rect"]
            Fi, Fix, Fiz = _net(g, p, w, xa, xb, za, zb)
            Vu = Ft - Fi
            Mz_sc = ((Ftx - Fix) - ps["xbar"] * Vu) * 12          # kip-in, varies shear along x
            Mx_sc = ((Ftz - Fiz) - ps["zbar"] * Vu) * 12
            d = g["d"]
            v0 = Vu / (ps["bo"] * d)
            vmax = 0.0
            for s in ps["segs"]:
                for x, z in ((s[0], s[1]), (s[2], s[3])):
                    v = v0 + ps["gamma_v_z"] * Mz_sc * (x - ps["xbar"]) * 12 / ps["Jz"] \
                        + ps["gamma_v_x"] * Mx_sc * (z - ps["zbar"]) * 12 / ps["Jx"]
                    vmax = max(vmax, abs(v))
            alts.append(dict(Vu2=Vu, Mz_sc=Mz_sc, Mx_sc=Mx_sc, vu=vmax * 1000, vu_direct=v0 * 1000))
        if alts:
            out.update(alts[0], punch_alts=alts)
    return out


# ---------------------------------------------------------------- normalize
def _bars(spec, label, default_size="#5", default_n=0):
    spec = spec or {}
    size = spec.get("size") or default_size
    db, ab = bar(size)
    n = int(num(spec.get("n"), f"{label}: number of bars", 0, 400, default=default_n))
    return {"size": size, "n": n, "db": db, "ab": ab, "As": n * ab}


def _common(m, g):
    g["fc"] = num(m.get("fc"), "f'c", 2500, 10000, default=4000)
    g["fy"] = num(m.get("fy"), "fy", 40000, 100000, default=60000)
    g["lam"] = num(m.get("lam"), "Lightweight factor λ", 0.75, 1.0, default=1.0)
    g["cover"] = num(m.get("cover"), "Cover", 1.5, 6, default=3)
    g["size_effect"] = bool(m.get("size_effect", False))
    g["hooks"] = bool(m.get("hooks", False))
    g["ld_excess"] = bool(m.get("ld_excess", True))
    g["qa"] = num(m.get("qa"), "Allowable soil bearing", 100, 100000, default=3000) / 1000
    g["qa_net"] = bool(m.get("qa_net", False))
    g["qa_inc_depth"] = num(m.get("qa_inc_depth"), "Bearing increase with depth", 0, 5000, default=0) / 1000
    g["qa_depth_base"] = num(m.get("qa_depth_base"), "Depth where the increase starts", 0, 50, default=1)
    g["qa_inc_width"] = num(m.get("qa_inc_width"), "Bearing increase with width", 0, 5000, default=0) / 1000
    g["qa_width_base"] = num(m.get("qa_width_base"), "Width where the increase starts", 0, 50, default=1)
    g["qa_max"] = num(m.get("qa_max"), "Maximum allowable bearing", 0, 200000, default=0) / 1000
    g["short_term"] = num(m.get("short_term"), "Short-term bearing increase factor", 1.0, 2.0, default=1.0)
    g["hs"] = num(m.get("soil_depth"), "Soil depth over the footing", 0, 30, default=0)
    g["gs"] = num(m.get("soil_density"), "Soil density", 0, 160, default=110) / 1000
    g["gc"] = num(m.get("conc_density"), "Concrete density", 90, 160, default=150) / 1000
    g["sur"] = num(m.get("surcharge"), "Surcharge", 0, 5000, default=0) / 1000
    g["mu"] = num(m.get("mu"), "Coefficient of friction", 0, 1.0, default=0.35)
    g["pp"] = num(m.get("passive"), "Passive pressure", 0, 2000, default=0) / 1000
    g["fs_ot"] = num(m.get("fs_ot"), "Minimum overturning factor of safety", 1.0, 5, default=1.5)
    g["fs_slide"] = num(m.get("fs_slide"), "Minimum sliding factor of safety", 1.0, 5, default=1.5)
    g["fs_uplift"] = num(m.get("fs_uplift"), "Minimum uplift factor of safety", 1.0, 5, default=1.5)
    g["SDS"] = num(m.get("SDS"), "SDS", 0, 4, default=1.0)
    g["rho"] = num(m.get("rho"), "Redundancy factor ρ", 1.0, 1.3, default=1.0)
    g["Df"] = g["hs"] + g["h"] / 12
    g["wf"] = g["gc"] * g["h"] / 12
    g["ws"] = g["gs"] * g["hs"]
    return g


def _normalize(m):
    m = m or {}
    g = {"strip": False, "kind": "spread"}
    g["L"] = num(m.get("length"), "Footing length", 1, 100, default=8)
    g["B"] = num(m.get("width"), "Footing width", 1, 100, default=8)
    g["B_bearing"] = g["B"]
    g["h"] = num(m.get("thickness"), "Footing thickness", 6, 120, default=18)
    _common(m, g)
    g["col_type"] = m.get("col_type") or "concrete"
    if g["col_type"] not in ("concrete", "steel"):
        raise DesignError("Column type must be concrete or steel.")
    g["col_shape"] = m.get("col_shape") or "rect"
    if g["col_shape"] == "round":
        dia = num(m.get("col_dia"), "Column diameter", 3, 120, default=18)
        side = dia * math.sqrt(math.pi / 4)                  # square of equal area, ACI 13.2.7.3
        cx = cz = side
        g["col_dia"] = dia
        col_area = math.pi * dia ** 2 / 4
    else:
        cx = num(m.get("col_x"), "Column dimension along X", 3, 240, default=18)
        cz = num(m.get("col_z"), "Column dimension along Z", 3, 240, default=18)
        col_area = cx * cz
    g["cx"], g["cz"] = cx, cz
    if g["col_type"] == "steel":
        px = num(m.get("plate_x"), "Base plate dimension along X", 3, 240, default=cx + 6)
        pz = num(m.get("plate_z"), "Base plate dimension along Z", 3, 240, default=cz + 6)
        if px < cx - 1e-9 or pz < cz - 1e-9:
            raise DesignError("The base plate cannot be smaller than the column.")
        g["px"], g["pz"] = px, pz
        ex_, ez_ = (cx + px) / 2, (cz + pz) / 2             # halfway between column face and plate edge
        g["A1x"], g["A1z"] = px, pz
    else:
        ex_, ez_ = cx, cz
        g["A1x"], g["A1z"] = cx, cz
    g["ax"], g["az"] = ex_, ez_                              # effective loaded area for the critical sections
    g["hx"], g["hz"] = ex_ / 24, ez_ / 24
    g["xc"] = num(m.get("offset_x"), "Column offset along X", -600, 600, default=0) / 12
    g["zc"] = num(m.get("offset_z"), "Column offset along Z", -600, 600, default=0) / 12
    if abs(g["xc"]) + g["A1x"] / 24 > g["L"] / 2 + 1e-9 or abs(g["zc"]) + g["A1z"] / 24 > g["B"] / 2 + 1e-9:
        raise DesignError("The column (or base plate) extends past the edge of the footing.")
    g["hp"] = num(m.get("ped_height"), "Pedestal height", 0, 240, default=0)
    g["hV"] = (g["hp"] + g["h"]) / 12
    g["Wped"] = g["gc"] * col_area / 144 * g["hp"] / 12 if g["col_type"] == "concrete" else 0.0
    g["fc_col"] = num(m.get("fc_col"), "Column f'c", 2500, 15000, default=g["fc"])
    g["bx"] = _bars(m.get("bars_x"), "Bottom bars along X", "#5", 0)
    g["bz"] = _bars(m.get("bars_z"), "Bottom bars along Z", "#5", 0)
    g["tx"] = _bars(m.get("top_x"), "Top bars along X", "#5", 0)
    g["tz"] = _bars(m.get("top_z"), "Top bars along Z", "#5", 0)
    g["top_cover"] = num(m.get("top_cover"), "Top cover", 1.5, 6, default=2)
    lower = m.get("bottom_layer") or "x"
    g["lower"] = lower
    h, c = g["h"], g["cover"]
    if lower == "x":
        g["dx"] = h - c - g["bx"]["db"] / 2
        g["dz"] = h - c - g["bx"]["db"] - g["bz"]["db"] / 2
    else:
        g["dz"] = h - c - g["bz"]["db"] / 2
        g["dx"] = h - c - g["bz"]["db"] - g["bx"]["db"] / 2
    g["d"] = (g["dx"] + g["dz"]) / 2
    if min(g["dx"], g["dz"]) <= 1:
        raise DesignError("The footing is too thin for the cover and bars.")
    g["loads"] = _loads(m)
    g["Wf"] = g["wf"] * g["L"] * g["B"]
    g["Ws"] = g["ws"] * g["L"] * g["B"]
    t = g["h"] / 12
    pas = g["pp"] * (g["hs"] + g["Df"]) / 2 * t              # kip per ft of footing face
    g["Ppx"], g["Ppz"] = pas * g["B"], pas * g["L"]
    g["punch_alts"] = punching_sections(g["L"], g["B"], g["xc"], g["zc"], g["hx"], g["hz"], g["d"])
    g["punch"] = g["punch_alts"][0] if g["punch_alts"] else None
    return g


# ---------------------------------------------------------------- shared checks
def _service_checks(g, svc, checks, steps):
    """Bearing, overturning, sliding and uplift checks from the service combination rows."""
    code = "ASCE 7-22 2.4"
    unstable = [r for r in svc if not r["stable"]]
    stable = [r for r in svc if r["stable"]]
    if unstable:
        r = unstable[0]
        why = "net uplift" if r["N"] <= 0 else "resultant outside the footing"
        checks.append({"name": f"Soil bearing ({r['name']})", "demand": 0.0, "capacity": round(r["qall"] * 1000, 1),
                       "unit": "psf", "dcr": 99.0, "ok": False, "ref": "IBC 1806.2", "note": f"No equilibrium: {why}",
                       "eq": ""})
        gov = None
    else:
        gov = max(stable, key=lambda r: r["qmax"] / r["qall"])
        note = "full contact" if gov["full"] else f"partial contact, {gov['contact'] * 100:.0f}% of the footing bearing"
        checks.append(check(f"Soil bearing ({gov['name']})", gov["qmax"] * 1000, gov["qall"] * 1000, unit="psf",
                            ref="IBC 1806.2; rigid footing, no soil tension", note=note))
    for ax, lab in (("x", "along X (about the Z edge)"), ("z", "along Z (about the X edge)")):
        rows = [r for r in svc if r.get("fs_ot_" + ax) is not None]
        if rows:
            w = min(rows, key=lambda r: r["fs_ot_" + ax])
            checks.append(_fs(f"Overturning {lab} ({w['name']})", w["fs_ot_" + ax], g["fs_ot"], ref=code,
                              note=f"resisting {w['Mr_' + ax]:.1f} / overturning {w['Mo_' + ax]:.1f} kip-ft"))
    rows = [r for r in svc if r["fs_slide"] is not None]
    if rows:
        w = min(rows, key=lambda r: r["fs_slide"])
        checks.append(_fs(f"Sliding ({w['name']})", w["fs_slide"], g["fs_slide"], ref="IBC 1806.3",
                          note=f"friction {w['friction']:.2f} + passive {w['passive']:.2f} vs {w['H']:.2f} kip"))
    rows = [r for r in svc if r["fs_uplift"] is not None]
    if rows:
        w = min(rows, key=lambda r: r["fs_uplift"])
        checks.append(_fs(f"Uplift ({w['name']})", w["fs_uplift"], g["fs_uplift"], ref=code,
                          note=f"resisting {w['down']:.1f} / uplift {w['uplift']:.1f} kip"))
    return gov


def _env(rows, key, fn=max, pick=None):
    best = None
    for r in rows:
        if not r["stable"] or key not in r:
            continue
        v = r[key]
        v = pick(v) if pick else v
        if best is None or fn(v, best[0]) == v and v != best[0]:
            best = (v, r["name"])
    return best or (0.0, "")


def _flexure_checks(g, checks, steps, lab, Mu, combo, bars, b, d, span_avail, suffix=""):
    """Flexure, minimum steel, spacing and development for one direction. Mu in kip-ft over width b (in)."""
    fc, fy, h = g["fc"], g["fy"], g["h"]
    fl = flexure(bars["As"], b, d, fc, fy)
    need = as_required(Mu * 12, b, d, fc, fy)
    amin = as_min_ratio(fy) * b * h
    steps.head(f"Flexure, bars along {lab}{suffix}")
    steps.add(f"Mu at the critical section ({combo})", Mu, "kip-ft", ref="ACI 13.2.7.1")
    steps.add("b, d", f"{b:.1f}, {d:.2f}", "in")
    steps.add("As provided", bars["As"], "in²", expr=bars["desc"])
    steps.add("a = As·fy / (0.85·f'c·b)", fl["a"], "in", ref="ACI 22.2.2.4.1")
    steps.add("εt = 0.003(d − c)/c", fl["et"], "", expr=f"c = a/β1 = {fl['c']:.3f} in; φ = {fl['phi']:.3f}", ref="ACI Table 21.2.2")
    steps.add("φMn = φ·As·fy·(d − a/2)", fl["phiMn"] / 12, "kip-ft")
    steps.add("As required for Mu", need if need is not None else "section too small", "in²")
    steps.add(f"As,min = {as_min_ratio(fy):.4f}·b·h", amin, "in²", ref="ACI 7.6.1.1 / 8.6.1.1")
    checks.append(check(f"Flexure, bars along {lab} ({combo})", Mu, fl["phiMn"] / 12, unit="kip-ft",
                        ref="ACI 318-19 22.2, 13.2.7.1", note=f"As req'd {need:.2f} in², provided {bars['As']:.2f} in²" if need is not None else "section too small"))
    checks.append(limit(f"Minimum steel, bars along {lab}", bars["As"], amin, unit="in²", ref="ACI 318-19 7.6.1.1 / 8.6.1.1"))
    s = bars["spacing"]
    if s is not None:
        smax = min((3 if g.get("strip") else 2) * h, 18.0)
        checks.append(limit(f"Bar spacing, bars along {lab}", s, smax, unit="in", kind="max", ref="ACI 318-19 7.7.2.3 / 8.7.2.2"))
        clear_min = max(1.0, bars["db"])
        checks.append(limit(f"Clear spacing, bars along {lab}", s - bars["db"], clear_min, unit="in", ref="ACI 318-19 25.2.1"))
        avail = span_avail * 12 - g["cover"]
        if g["hooks"]:
            dl = hook_development(bars["size"], fc, fy, g["cover"], s, g["lam"])
            ld = dl["ld"]
            steps.add("ldh = fy·ψr·ψo·ψc / (55λ√f'c)·db^1.5 ≥ 8db, 6 in", ld, "in",
                      expr=f"ψr = {dl['psi_r']}, ψo = {dl['psi_o']}, ψc = {dl['psi_c']:.2f}", ref="ACI 25.4.3.1")
            ref, note = "ACI 318-19 25.4.3.1", "standard hooks at the ends"
        else:
            dl = development_length(bars["size"], fc, fy, g["cover"], s, g["lam"])
            ld = dl["ld"]
            steps.add("ld (Eq. 25.4.2.4a, Ktr = 0)", ld, "in",
                      expr=f"cb = {dl['cb']:.2f} in, (cb+Ktr)/db = {dl['conf']:.2f}, ψs = {dl['psi_s']}, ψg = {dl['psi_g']}", ref="ACI 25.4.2.4")
            ref, note = "ACI 318-19 25.4.2.4 (detailed)", "straight bars; hook the ends if this fails"
            if g["ld_excess"] and need is not None and 0 < need < bars["As"]:
                ld = max(12.0, ld * need / bars["As"])
                steps.add("ld × As,required / As,provided ≥ 12 in", ld, "in", ref="ACI 25.4.10.1")
                ref, note = "ACI 318-19 25.4.2.4, 25.4.10.1", "straight bars, reduced for excess steel; hook the ends if this fails"
        steps.add("Length available beyond the critical section", avail, "in", expr="projection − end cover")
        checks.append(check(f"Development, bars along {lab}", ld, max(avail, 0.0), unit="in", ref=ref, note=note))
    return {"phiMn": fl["phiMn"] / 12, "As_req": need, "As_min": amin, "phi": fl["phi"], "et": fl["et"], "Mu": Mu,
            "combo": combo, "d": d, "b": b}


def _top_check(g, checks, steps, lab, Mneg, combo, bars, b, d_top):
    """Negative moment in the footing projection (uplift side): top bars, or plain concrete."""
    if Mneg >= -1e-6:
        return
    Mu = -Mneg
    if bars and bars["As"] > 0:
        fl = flexure(bars["As"], b, d_top, g["fc"], g["fy"])
        checks.append(check(f"Top steel, bars along {lab} ({combo})", Mu, fl["phiMn"] / 12, unit="kip-ft", ref="ACI 318-19 22.2",
                            note="footing and soil weight over the zone with little or no soil pressure"))
    else:
        S = b * (g["h"] - 2) ** 2 / 6
        phiMn = 0.60 * 5 * g["lam"] * math.sqrt(g["fc"]) * S / 12000
        steps.add(f"Top tension along {lab}: plain concrete φMn = 0.60·5λ√f'c·Sm", phiMn, "kip-ft", expr="h reduced 2 in (14.5.1.7)", ref="ACI 14.5.2.1")
        checks.append(check(f"Top tension, plain concrete, along {lab} ({combo})", Mu, phiMn, unit="kip-ft", ref="ACI 318-19 14.5.2.1",
                            note="no top bars: footing and soil weight carried by plain concrete flexure"))


def _shear_check(g, checks, steps, lab, Vu, combo, b, d, As):
    rho = As / (b * d)
    Vc = vc_one_way(g["fc"], b, d, rho, g["lam"], g["size_effect"])
    ls = lambda_s(d) if g["size_effect"] else 1.0
    steps.head(f"One-way shear, section across {lab}")
    steps.add(f"Vu at d from the critical section ({combo})", Vu, "kip", ref="ACI 13.2.7.2, 7.4.3.2")
    steps.add("ρw = As / (b·d)", f"{rho:.4f}", "", expr=f"b = {b:.1f} in, d = {d:.2f} in")
    steps.add("λs", ls, "", expr="applied" if g["size_effect"] else "neglected (13.2.6.2)", ref="ACI 22.5.5.1.3")
    steps.add("Vc = 8·λs·λ·ρw^(1/3)·√f'c·b·d ≤ 5λ√f'c·b·d", Vc, "kip", ref="ACI Table 22.5.5.1(c)")
    steps.add("φVc = 0.75·Vc", 0.75 * Vc, "kip", ref="ACI Table 21.2.1")
    checks.append(check(f"One-way shear, section across {lab} ({combo})", Vu, 0.75 * Vc, unit="kip",
                        ref="ACI 318-19 Table 22.5.5.1(c)", note=f"ρw = {rho:.4f}, no shear reinforcement"))
    return {"Vu": Vu, "phiVc": 0.75 * Vc, "rho": rho, "combo": combo}


def _dev_note(g):
    if g["hooks"]:
        return "standard hooks, Eq. 25.4.3.1a without confining reinforcement (uncoated bars)."
    return ("straight uncoated bars, Eq. 25.4.2.4a with Ktr = 0"
            + (", reduced by As,required/As,provided (25.4.10.1), not less than 12 in." if g["ld_excess"] else "."))


def _spacing(b, cover, bars):
    if bars["n"] >= 2:
        return (b - 2 * cover - bars["db"]) / (bars["n"] - 1)
    return None


def _svc_public(rows):
    out = []
    for r in rows:
        out.append({k: (round(v, 4) if isinstance(v, float) else v) for k, v in r.items()
                    if k in ("name", "ref", "N", "ex", "ez", "qmax", "qmin", "qall", "contact", "stable", "full",
                             "fs_ot_x", "fs_ot_z", "fs_slide", "fs_uplift", "H")})
    return out


def _str_public(rows):
    out = []
    for r in rows:
        d = {"name": r["name"], "ref": r["ref"], "Pu": round(r["Pu"], 3), "stable": r["stable"]}
        if r["stable"]:
            d.update(qmax=round(r["qmax"], 4), contact=round(r["contact"], 4),
                     Mux=round(max(r["Mx_faces"]), 3), Vux=round(max(abs(v) for v in r["Vx_faces"]), 3))
            if "Mz_faces" in r:
                d.update(Muz=round(max(r["Mz_faces"]), 3), Vuz=round(max(abs(v) for v in r["Vz_faces"]), 3))
            if "vu" in r:
                d.update(Vu2=round(r["Vu2"], 3), vu=round(r["vu"], 2))
        out.append(d)
    return out


def _pressure_view(g, gov):
    if not gov or not gov.get("sp"):
        return None
    sp = gov["sp"]
    return {"combo": gov["name"], "p": [round(v, 6) for v in sp["p"]], "corners": [round(v, 4) for v in sp["corners"]],          # (-x,-z), (+x,-z), (+x,+z), (-x,+z)
            "contact": [[round(x, 4), round(z, 4)] for x, z in sp["contact"]], "ratio": round(sp["ratio"], 4),
            "qmax": round(sp["qmax"], 4), "qall": round(gov["qall"], 4), "ex": round(gov["ex"], 4), "ez": round(gov["ez"], 4),
            "N": round(gov["N"], 3), "full": sp["full"]}


# ---------------------------------------------------------------- spread footing
def analyze(model: dict) -> dict:
    g = _normalize(model)
    steps, checks = Steps(), []
    L, B, h, fc, fy = g["L"], g["B"], g["h"], g["fc"], g["fy"]
    svc_c, str_c = _combo_sets(g)
    svc = [_service(g, c) for c in svc_c]
    stg = [_strength(g, c) for c in str_c]

    steps.head("Footing and soil")
    steps.add("Plan L × B", f"{L:g} × {B:g}", "ft", expr=f"thickness {h:g} in")
    steps.add("Footing weight", g["Wf"], "kip", expr=f"{g['gc'] * 1000:.0f} pcf")
    if g["Ws"]:
        steps.add("Soil over the footing", g["Ws"], "kip", expr=f"{g['hs']:g} ft at {g['gs'] * 1000:.0f} pcf")
    if g["Wped"]:
        steps.add("Pedestal weight", g["Wped"], "kip")
    steps.add("Allowable bearing (sustained)", _allowable(g, False) * 1000, "psf",
              expr="net allowable + overburden" if g["qa_net"] else "gross", ref="IBC 1806.2")
    if g["short_term"] > 1:
        steps.add("Allowable bearing (with W or E)", _allowable(g, True) * 1000, "psf", expr=f"× {g['short_term']:g}", ref="IBC 1806.1")
    gov = _service_checks(g, svc, checks, steps)
    if gov:
        steps.head(f"Soil bearing, {gov['name']}")
        steps.add("Total vertical load N", gov["N"], "kip", expr="column + pedestal + footing + soil")
        steps.add("Eccentricity ex, ez", f"{gov['ex'] * 12:.2f}, {gov['ez'] * 12:.2f}", "in",
                  expr=f"kern L/6 = {L * 2:.1f} in, B/6 = {B * 2:.1f} in")
        steps.add("qmax", gov["qmax"] * 1000, "psf",
                  expr="N/A·(1 + 6ex/L + 6ez/B)" if gov["full"] else f"contact zone solved, {gov['contact'] * 100:.0f}% bearing")
        steps.add("qmin", gov["qmin"] * 1000, "psf")

    bad = [r for r in stg if not r["stable"]]
    xproj = (L / 2 - (g["xc"] + g["hx"]), L / 2 + (g["xc"] - g["hx"]))          # +x, -x projections (ft)
    zproj = (B / 2 - (g["zc"] + g["hz"]), B / 2 + (g["zc"] - g["hz"]))
    res = {}
    if bad:
        checks.append({"name": f"Strength combination {bad[0]['name']}", "demand": 0.0, "capacity": 0.0, "unit": "",
                       "dcr": 99.0, "ok": False, "ref": "ASCE 7-22 2.3", "eq": "",
                       "note": "No equilibrium under factored loads (uplift or resultant outside the footing)"})
    good = [r for r in stg if r["stable"]]
    if good:
        checks.append(limit("Depth above the bottom bars", min(g["dx"], g["dz"]), 6.0, unit="in", ref="ACI 318-19 13.3.1.2"))
        g["bx"]["spacing"], g["bz"]["spacing"] = _spacing(B * 12, g["cover"], g["bx"]), _spacing(L * 12, g["cover"], g["bz"])
        g["bx"]["desc"] = f"{g['bx']['n']} {g['bx']['size']} along X"
        g["bz"]["desc"] = f"{g['bz']['n']} {g['bz']['size']} along Z"
        # one-way shear
        Vx = _env(good, "Vx_faces", pick=lambda v: max(abs(v[0]), abs(v[1])))
        Vz = _env(good, "Vz_faces", pick=lambda v: max(abs(v[0]), abs(v[1])))
        res["shear_x"] = _shear_check(g, checks, steps, "X", Vx[0], Vx[1], B * 12, g["dx"], g["bx"]["As"])
        res["shear_z"] = _shear_check(g, checks, steps, "Z", Vz[0], Vz[1], L * 12, g["dz"], g["bz"]["As"])
        # two-way shear
        ps = g["punch"]
        if ps:
            beta = max(g["ax"], g["az"]) / min(g["ax"], g["az"])
            best = None                       # section with the highest vu / φvc (22.6.4.1: minimum bo governs)
            for i, sec in enumerate(g["punch_alts"]):
                tw_i = vc_two_way(fc, g["d"], sec["bo"], beta, sec["alpha_s"], g["lam"], g["size_effect"])
                w_i = max((r for r in good if "punch_alts" in r), key=lambda r: r["punch_alts"][i]["vu"])
                ratio = w_i["punch_alts"][i]["vu"] / tw_i["vc"]
                if best is None or ratio > best[0] * 1.0001:
                    best = (ratio, sec, tw_i, {**w_i["punch_alts"][i], "name": w_i["name"]}, i)
            _, ps, tw, w, alt_i = best
            g["punch"] = ps
            steps.head("Two-way (punching) shear")
            steps.add("Critical section at d/2", f"{ps['b1']:.2f} × {ps['b2']:.2f}", "in",
                      expr=f"{ps['kind']} ({len(ps['segs'])} sides), d = {g['d']:.2f} in", ref="ACI 22.6.4.1")
            steps.add("bo", ps["bo"], "in")
            steps.add(f"Vu across the section ({w['name']})", w["Vu2"], "kip", expr="net pressure outside the critical section")
            steps.add("vu,direct = Vu / (bo·d)", w["vu_direct"], "psi")
            if abs(w["Mz_sc"]) > 1e-6 or abs(w["Mx_sc"]) > 1e-6:
                steps.add("Unbalanced moments Msc (X, Z directions)", f"{w['Mz_sc'] / 12:.2f}, {w['Mx_sc'] / 12:.2f}", "kip-ft",
                          expr="about the centroid of the critical section")
                steps.add("γv (X, Z directions)", f"{ps['gamma_v_z']:.3f}, {ps['gamma_v_x']:.3f}", "", expr="γv = 1 − 1/(1 + (2/3)√(b1/b2))", ref="ACI 8.4.4.2.2, 8.4.2.2.2")
                steps.add("Jc (X, Z directions)", f"{ps['Jz']:.0f}, {ps['Jx']:.0f}", "in⁴", ref="ACI R8.4.4.2.3")
            steps.add("vu = Vu/(bo·d) + γv·Msc·c/Jc", w["vu"], "psi", ref="ACI 8.4.4.2.3")
            e = tw["exprs"]
            steps.add("vc coefficients: 4, 2 + 4/β, 2 + αs·d/bo", f"{e['a']:.2f}, {e['b']:.2f}, {e['c']:.2f}", "",
                      expr=f"β = {beta:.2f}, αs = {ps['alpha_s']}", ref="ACI Table 22.6.5.2")
            steps.add("λs", tw["lambda_s"], "", expr="applied" if g["size_effect"] else "neglected (13.2.6.2)", ref="ACI 22.5.5.1.3")
            steps.add("φvc = 0.75·vc", 0.75 * tw["vc"], "psi")
            checks.append(check(f"Two-way shear ({w['name']})", w["vu"], 0.75 * tw["vc"], unit="psi",
                                ref=f"ACI 318-19 Table 22.6.5.2({tw['governs']}), 8.4.4.2",
                                note=f"{ps['kind']} section{' run to the footing edge' if alt_i else ''}, bo = {ps['bo']:.1f} in" + (", with unbalanced moment" if w["vu"] > w["vu_direct"] * 1.001 else "")))
            res["punch"] = {"vu": w["vu"], "phivc": 0.75 * tw["vc"], "Vu": w["Vu2"], "bo": ps["bo"], "combo": w["name"],
                            "kind": ps["kind"], "rect": [round(v, 4) for v in ps["rect"]], "sides": ps["sides"]}
        # flexure
        Mx = _env(good, "Mx_faces", pick=max)
        Mz = _env(good, "Mz_faces", pick=max)
        ix = max(good, key=lambda r: max(r["Mx_faces"]))["Mx_faces"]
        iz = max(good, key=lambda r: max(r["Mz_faces"]))["Mz_faces"]
        res["flex_x"] = _flexure_checks(g, checks, steps, "X", max(Mx[0], 0.0), Mx[1], g["bx"], B * 12, g["dx"],
                                        xproj[0] if ix[1] >= ix[0] else xproj[1])
        res["flex_z"] = _flexure_checks(g, checks, steps, "Z", max(Mz[0], 0.0), Mz[1], g["bz"], L * 12, g["dz"],
                                        zproj[0] if iz[1] >= iz[0] else zproj[1])
        long_is_x = L >= B
        ratio = max(L, B) / min(L, B)
        if ratio > 1.001:
            gam = 2 / (ratio + 1)
            short = "Z" if long_is_x else "X"
            steps.add(f"Band steel: fraction of the bars along {short} within the centre band", gam, "",
                      expr=f"γs = 2/(β + 1), β = {ratio:.2f}; band width = {min(L, B):g} ft", ref="ACI 13.3.3.3")
        Nx = _env(good, "Mx_faces", fn=min, pick=min)
        Nz = _env(good, "Mz_faces", fn=min, pick=min)
        dtop = h - g["top_cover"] - 0.5
        _top_check(g, checks, steps, "X", Nx[0], Nx[1], g["tx"], B * 12, dtop)
        _top_check(g, checks, steps, "Z", Nz[0], Nz[1], g["tz"], L * 12, dtop - 0.6)
        # bearing at the column / footing interface
        Pu = max(r["Pu"] for r in good)
        if Pu > 0:
            A1 = g["A1x"] * g["A1z"] if g["col_shape"] != "round" or g["col_type"] == "steel" else math.pi * g["col_dia"] ** 2 / 4
            ex_ = min(2 * h, (L / 2 - abs(g["xc"])) * 12 - g["A1x"] / 2)
            ez_ = min(2 * h, (B / 2 - abs(g["zc"])) * 12 - g["A1z"] / 2)
            sc = max(1.0, min((g["A1x"] + 2 * ex_) / g["A1x"], (g["A1z"] + 2 * ez_) / g["A1z"]))
            k = min(sc, 2.0)                                # √(A2/A1) with A2 geometrically similar
            Bn = 0.85 * fc * A1 * k / 1000
            steps.head("Bearing at the base of the column")
            steps.add("A1", A1, "in²")
            steps.add("√(A2/A1) ≤ 2", k, "", expr="A2: frustum at 1V:2H inside the footing", ref="ACI 22.8.3.2")
            steps.add("φBn = 0.65·0.85·f'c·A1·√(A2/A1)", 0.65 * Bn, "kip", ref="ACI Table 22.8.3.2, 21.2.1")
            cap, note = 0.65 * Bn, "footing concrete"
            if g["col_type"] == "concrete":
                Bc = 0.65 * 0.85 * g["fc_col"] * A1 / 1000
                if Bc < cap:
                    cap, note = Bc, "column concrete"
                note += "; dowels of at least 0.005·Ag are required across the interface (16.3.4.1)"
            checks.append(check("Bearing at the column base", Pu, cap, unit="kip", ref="ACI 318-19 22.8.3.2, 16.3.3.4", note=note))
            res["bearing"] = {"Pu": Pu, "phiBn": cap}

    sm = summarize(checks)
    notes = [
        "Soil pressure: rigid footing on a linear, compression-only subgrade. Outside the kern the contact zone is solved for "
        "equilibrium (uniaxial or biaxial), so pressures are not limited to the P/A ± M/S formulas.",
        "Bearing, overturning, sliding and uplift use ASCE 7-22 allowable stress combinations (2.4.1, 2.4.5); concrete design uses the "
        "strength combinations (2.3.1, 2.3.6). Wind combinations are run with the wind loads as entered and reversed.",
        "Sign convention: +Mz moves the soil resultant toward +X, +Mx toward +Z. Shears act at the top of the pedestal "
        f"({g['hV'] * 12:.0f} in above the bearing surface).",
        "Critical sections: face of a concrete column or pedestal; halfway between the column face and the edge of the base plate for a "
        "steel column (ACI 13.2.7.1). Round columns are treated as a square of equal area (13.2.7.3). Shear sections are measured "
        "from these locations (13.2.7.2).",
        ("The size effect factor λs is applied to one-way and two-way shear." if g["size_effect"] else
         "The size effect factor λs is neglected for one-way and two-way shear as permitted for isolated footings (ACI 13.2.6.2)."),
        "One-way shear and flexure use the full footing width at each section. Development is measured from the critical section on "
        "the side with the larger moment: " + _dev_note(g),
        "Overturning: resisting moment from the downward loads about the toe; applied moments, shear × height and any uplift are "
        "overturning. Sliding: friction on the total vertical load plus passive pressure on the footing edge (IBC 1806.3.1).",
        "Soil weight is taken over the full plan area. Factored net pressures are the soil pressure less the factored footing, soil and "
        "surcharge weight.",
    ]
    if g["short_term"] > 1:
        notes.append("A short-term bearing increase is applied to combinations with wind or seismic. IBC 1806.1 permits it only with the "
                     "alternative basic combinations of 1605.2 or where the geotechnical report allows it.")
    if len(g["punch_alts"]) > 1:
        notes.append("Two-way shear is checked on the section at d/2 and on the shorter section that runs to the nearest "
                     "footing edge (ACI 22.6.4.1, minimum bo); the more severe is reported.")
    if g["punch"] is None:
        notes.append("The two-way critical section falls outside the footing on three or more sides; one-way shear governs.")
    return {"ok": sm["ok"], "max_dcr": sm["max_dcr"], "governing": sm["governing"], "checks": checks, "steps": steps.list(),
            "notes": notes, "kind": "spread",
            "geom": {"L": L, "B": B, "h": h, "xc": g["xc"], "zc": g["zc"], "cx": g["cx"], "cz": g["cz"], "round": g["col_shape"] == "round",
                     "dia": g.get("col_dia"), "px": g.get("px"), "pz": g.get("pz"), "hx": g["hx"], "hz": g["hz"],
                     "dx": g["dx"], "dz": g["dz"], "d": g["d"], "hs": g["hs"], "hp": g["hp"], "col_type": g["col_type"]},
            "bars": {"x": {k: g["bx"].get(k) for k in ("size", "n", "As", "spacing")},
                     "z": {k: g["bz"].get(k) for k in ("size", "n", "As", "spacing")}},
            "weights": {"footing": g["Wf"], "soil": g["Ws"], "pedestal": g["Wped"]},
            "pressure": _pressure_view(g, gov), "qall": _allowable(g, False),
            "service": _svc_public(svc), "strength": _str_public(stg), **res}


def _pick_bars(As_need, b, h, cover, fc, fy, lam, avail_in, sizes=("#5", "#6", "#7", "#8", "#9", "#10", "#4"),
               hooks=False, As_req=None, excess=True):
    """Fewest-bars layout meeting area, spacing and development; prefers a spacing of 6 in or more."""
    smax = min(3 * h, 18.0)
    fallback = None
    for size in sizes:
        db, ab = bar(size)
        n = max(2, math.ceil(As_need / ab - 1e-9), math.ceil((b - 2 * cover - db) / smax - 1e-9) + 1)
        s = (b - 2 * cover - db) / (n - 1)
        if s - db < max(1.0, db):
            continue
        if hooks:
            ld = hook_development(size, fc, fy, cover, s, lam)["ld"]
        else:
            ld = development_length(size, fc, fy, cover, s, lam)["ld"]
            if excess and As_req and As_req < n * ab:
                ld = max(12.0, ld * As_req / (n * ab))
        cand = {"size": size, "n": int(n)}
        if ld > avail_in:
            continue
        if fallback is None:
            fallback = cand
        if s >= 6.0:
            return cand
    return fallback


def _size_plan(model, ratio, long_axis, step=0.25, max_dim=60.0):
    """Smallest plan (multiples of 3 in) passing the soil and stability checks."""
    g = _normalize(dict(model, length=50, width=50))
    svc_c, _ = _combo_sets(g)
    Pmax = max(sum(c["factors"].get(t, 0) * ld["P"] for t, ld in g["loads"].items()) for c in svc_c)
    side = max(2.0, math.sqrt(max(Pmax, 1.0) / (g["qa"] * g["short_term"] * ratio)))
    b = max(math.floor(side / step) * step, 1.0)
    min_x = (abs(g["xc"]) + g["A1x"] / 24) * 2
    min_z = (abs(g["zc"]) + g["A1z"] / 24) * 2
    while b <= max_dim:
        Ld, Bd = (ratio * b, b) if long_axis == "x" else (b, ratio * b)
        Ld = math.ceil(Ld / step - 1e-9) * step
        if Ld >= min_x and Bd >= min_z:
            mm = dict(model, length=Ld, width=Bd)
            gg = _normalize(mm)
            chk = []
            _service_checks(gg, [_service(gg, c) for c in svc_c], chk, Steps())
            if all(c["ok"] for c in chk):
                return Ld, Bd
        b += step
    return None


def design(model: dict, count=3) -> list:
    """Size the plan (to 3 in) for bearing and stability, then the thickness (2 in steps) and
    bottom bars for strength. Returns up to `count` options: square and, when there is a
    moment or shear, rectangular footings elongated in the direction of the eccentricity."""
    m = dict(model or {})
    g0 = _normalize(dict(m, length=50, width=50))
    if not g0["loads"]:
        raise DesignError("Enter the column loads first.")
    mz = sum(abs(ld["Mz"]) + abs(ld["Vx"]) * g0["hV"] for ld in g0["loads"].values()) + abs(g0["xc"]) * 1e-3
    mx = sum(abs(ld["Mx"]) + abs(ld["Vz"]) * g0["hV"] for ld in g0["loads"].values()) + abs(g0["zc"]) * 1e-3
    shapes_ = [(1.0, "x")]
    if mz > 1e-6 or mx > 1e-6 or g0["xc"] or g0["zc"]:
        axis = "x" if mz >= mx else "z"
        shapes_ += [(1.25, axis), (1.5, axis)]
    out = []
    for ratio, axis in shapes_:
        for h in range(12, 73, 2):
            trial = dict(m, thickness=h, bars_x={"size": "#5", "n": 2}, bars_z={"size": "#5", "n": 2})
            try:
                plan = _size_plan(trial, ratio, axis)
            except DesignError:
                continue
            if not plan:
                break
            trial.update(length=plan[0], width=plan[1])
            try:
                r = analyze(trial)
                if "flex_x" not in r:
                    continue
                picks, hooks = {}, g0["hooks"]
                for key, bkey, b, proj in (("flex_x", "bars_x", plan[1] * 12, "x"), ("flex_z", "bars_z", plan[0] * 12, "z")):
                    fx = r[key]
                    if fx["As_req"] is None:
                        picks = None
                        break
                    gg = r["geom"]
                    avail = ((plan[0] / 2 - abs(gg["xc"]) - gg["hx"]) if proj == "x" else (plan[1] / 2 - abs(gg["zc"]) - gg["hz"])) * 12 - g0["cover"]
                    args = (max(fx["As_req"], fx["As_min"]), b, h, g0["cover"], g0["fc"], g0["fy"], g0["lam"], max(avail, 0))
                    pk = None if hooks else _pick_bars(*args, As_req=fx["As_req"], excess=g0["ld_excess"])
                    if not pk:
                        pk = _pick_bars(*args, hooks=True)
                        hooks = bool(pk)
                    if not pk:
                        picks = None
                        break
                    picks[bkey] = pk
                if not picks:
                    continue
                trial.update(picks, hooks=hooks)
                r = analyze(trial)
                if not r["ok"]:                             # d changed with the bar size: add a bar each way once
                    for bkey in ("bars_x", "bars_z"):
                        trial[bkey] = {"size": trial[bkey]["size"], "n": trial[bkey]["n"] + 1}
                    r = analyze(trial)
            except DesignError:
                continue
            if r["ok"]:
                out.append({"length": plan[0], "width": plan[1], "thickness": h, "bars_x": trial["bars_x"], "bars_z": trial["bars_z"],
                            "hooks": bool(trial.get("hooks")),
                            "volume": round(plan[0] * plan[1] * h / 12 / 27, 2), "max_dcr": round(r["max_dcr"], 3),
                            "governing": r["governing"],
                            "qmax": round(r["pressure"]["qmax"] * 1000) if r["pressure"] else None})
                break
    seen, uniq = set(), []
    for o in sorted(out, key=lambda o: o["volume"]):
        k = (o["length"], o["width"], o["thickness"])
        if k not in seen:
            seen.add(k)
            uniq.append(o)
    return uniq[:count]


# ---------------------------------------------------------------- wall footing
def _normalize_wall(m):
    """Wall footing, per foot of wall, mapped onto a 1 ft wide strip (X across the footing).

    model = {"width": 3.0 (ft), "thickness": 12 (in), "wall_t": 8 (in), "wall_type": "concrete"|"masonry",
             "offset": 0 (in, wall centre from footing centre), "load_height": 0 (in, height of V above the footing top),
             "bars": {"size": "#5", "spacing": 12}, "long": {"size": "#5", "n": 3},
             "loads": {"D": {"P": 4.0 klf, "M": 0 kip-ft/ft, "V": 0 klf}, ...}, + the soil and material keys of the spread footing}
    """
    m = m or {}
    g = {"strip": True, "kind": "wall", "B": 1.0}
    g["L"] = num(m.get("width"), "Footing width", 0.75, 40, default=3)
    g["B_bearing"] = 1e9                                      # least dimension is the footing width
    g["h"] = num(m.get("thickness"), "Footing thickness", 6, 72, default=12)
    _common(m, g)
    g["wall_type"] = m.get("wall_type") or "concrete"
    if g["wall_type"] not in ("concrete", "masonry"):
        raise DesignError("Wall type must be concrete or masonry.")
    tw = num(m.get("wall_t"), "Wall thickness", 3, 60, default=8)
    g["tw"] = tw
    eff = tw if g["wall_type"] == "concrete" else tw / 2      # masonry: halfway between centre and face
    g["ax"], g["az"] = eff, 12.0
    g["hx"], g["hz"] = eff / 24, 0.5
    g["A1x"], g["A1z"] = tw, 12.0
    g["xc"] = num(m.get("offset"), "Wall offset", -240, 240, default=0) / 12
    g["zc"] = 0.0
    if abs(g["xc"]) + tw / 24 > g["L"] / 2 + 1e-9:
        raise DesignError("The wall extends past the edge of the footing.")
    g["hp"] = num(m.get("load_height"), "Height of the lateral load above the footing", 0, 600, default=0)
    g["hV"] = (g["hp"] + g["h"]) / 12
    g["Wped"] = 0.0
    b = m.get("bars") or {}
    size = b.get("size") or "#5"
    db, ab = bar(size)
    s = num(b.get("spacing"), "Transverse bar spacing", 2, 48, default=12)
    g["bx"] = {"size": size, "n": 12 / s, "db": db, "ab": ab, "As": ab * 12 / s, "spacing": s, "desc": f"{size} at {s:g} in"}
    g["bl"] = _bars(m.get("long"), "Longitudinal bars", "#5", 0)
    g["dx"] = g["dz"] = g["d"] = g["h"] - g["cover"] - db / 2
    if g["dx"] <= 1:
        raise DesignError("The footing is too thin for the cover and bars.")
    raw = m.get("loads") or {}
    conv = {t: {"P": (raw.get(t) or {}).get("P"), "Mz": (raw.get(t) or {}).get("M"), "Vx": (raw.get(t) or {}).get("V")} for t in TYPES}
    g["loads"] = _loads({"loads": conv})
    g["Wf"] = g["wf"] * g["L"]
    g["Ws"] = g["ws"] * g["L"]
    g["Ppx"] = g["pp"] * (g["hs"] + g["Df"]) / 2 * g["h"] / 12
    g["Ppz"] = 0.0
    g["punch"] = None
    return g


def analyze_wall(model: dict) -> dict:
    g = _normalize_wall(model)
    steps, checks = Steps(), []
    W, h, fy = g["L"], g["h"], g["fy"]
    svc_c, str_c = _combo_sets(g)
    svc = [_service(g, c) for c in svc_c]
    stg = [_strength(g, c) for c in str_c]
    steps.head("Footing and soil (per foot of wall)")
    steps.add("Width × thickness", f"{W:g} ft × {h:g} in", "")
    steps.add("Footing weight", g["Wf"] * 1000, "plf")
    if g["Ws"]:
        steps.add("Soil over the footing", g["Ws"] * 1000, "plf")
    steps.add("Allowable bearing (sustained)", _allowable(g, False) * 1000, "psf",
              expr="net allowable + overburden" if g["qa_net"] else "gross", ref="IBC 1806.2")
    gov = _service_checks(g, svc, checks, steps)
    for c in checks:
        c["name"] = c["name"].replace("Overturning along X (about the Z edge)", "Overturning about the toe")
    if gov:
        e = gov["ex"]
        steps.head(f"Soil bearing, {gov['name']}")
        steps.add("Total vertical load N", gov["N"] * 1000, "plf")
        steps.add("Eccentricity e", e * 12, "in", expr=f"kern B/6 = {W * 2:.1f} in")
        steps.add("qmax", gov["qmax"] * 1000, "psf",
                  expr="N/B·(1 + 6e/B)" if gov["full"] else "2N / (3(B/2 − e)), partial contact")
        steps.add("qmin", gov["qmin"] * 1000, "psf")
    res = {}
    good = [r for r in stg if r["stable"]]
    if len(good) < len(stg):
        bad = [r for r in stg if not r["stable"]][0]
        checks.append({"name": f"Strength combination {bad['name']}", "demand": 0.0, "capacity": 0.0, "unit": "", "dcr": 99.0,
                       "ok": False, "ref": "ASCE 7-22 2.3", "eq": "",
                       "note": "No equilibrium under factored loads (uplift or resultant outside the footing)"})
    if good:
        checks.append(limit("Depth above the bottom bars", g["dx"], 6.0, unit="in", ref="ACI 318-19 13.3.1.2"))
        Vx = _env(good, "Vx_faces", pick=lambda v: max(abs(v[0]), abs(v[1])))
        res["shear"] = _shear_check(g, checks, steps, "the footing", Vx[0], Vx[1], 12.0, g["dx"], g["bx"]["As"])
        Mx = _env(good, "Mx_faces", pick=max)
        ix = max(good, key=lambda r: max(r["Mx_faces"]))["Mx_faces"]
        proj = (W / 2 - (g["xc"] + g["hx"]), W / 2 + (g["xc"] - g["hx"]))
        res["flex"] = _flexure_checks(g, checks, steps, "the width (transverse)", max(Mx[0], 0.0), Mx[1], g["bx"], 12.0, g["dx"],
                                      proj[0] if ix[1] >= ix[0] else proj[1])
        for c in checks:
            c["name"] = c["name"].replace("One-way shear, section across the footing", "One-way shear") \
                .replace("bars along the width (transverse)", "transverse bars")
        Nx = _env(good, "Mx_faces", fn=min, pick=min)
        _top_check(g, checks, steps, "the width", Nx[0], Nx[1], None, 12.0, h - 2.5)
        # longitudinal shrinkage and temperature steel
        Ag = W * 12 * h
        need = as_min_ratio(fy) * Ag
        steps.head("Longitudinal steel")
        steps.add(f"As,min = {as_min_ratio(fy):.4f}·Ag", need, "in²", expr=f"Ag = {Ag:.0f} in²", ref="ACI 24.4.3.2")
        checks.append(limit("Longitudinal shrinkage and temperature steel", g["bl"]["As"], need, unit="in²", ref="ACI 318-19 24.4.3.2",
                            note=f"{g['bl']['n']} {g['bl']['size']} continuous"))
        if g["bl"]["n"] >= 2:
            sl = (W * 12 - 2 * g["cover"] - g["bl"]["db"]) / (g["bl"]["n"] - 1)
            checks.append(limit("Longitudinal bar spacing", sl, min(5 * h, 18.0), unit="in", kind="max", ref="ACI 318-19 24.4.3.3"))
    sm = summarize(checks)
    notes = [
        "Design is per foot of wall. Soil pressure: rigid strip on compression-only soil; outside the middle third the pressure is "
        "triangular, qmax = 2N / (3(B/2 − e)).",
        "Bearing, overturning and sliding use ASCE 7-22 allowable stress combinations; concrete design uses the strength combinations. "
        "Wind combinations are run with the wind loads as entered and reversed.",
        ("Critical section for moment at the face of the concrete wall (ACI 13.2.7.1)." if g["wall_type"] == "concrete" else
         "Critical section for moment halfway between the centre and the face of the masonry wall (ACI 13.2.7.1)."),
        "One-way shear is checked at d from the critical section for moment (13.2.7.2, 7.4.3.2) with Table 22.5.5.1(c); "
        + ("λs is applied." if g["size_effect"] else "λs is neglected as permitted for one-way shallow foundations (13.2.6.2)."),
        "Positive M moves the soil resultant toward +X (the right side of the section). V acts at the entered height above the top of the footing.",
        "Transverse bars are bottom bars developed from the critical section: " + _dev_note(g),
        "Longitudinal bars are checked for shrinkage and temperature only; the footing is not designed to span along the wall.",
    ]
    return {"ok": sm["ok"], "max_dcr": sm["max_dcr"], "governing": sm["governing"], "checks": checks, "steps": steps.list(),
            "notes": notes, "kind": "wall",
            "geom": {"W": W, "h": h, "tw": g["tw"], "xc": g["xc"], "hx": g["hx"], "d": g["dx"], "hs": g["hs"], "wall_type": g["wall_type"],
                     "hp": g["hp"]},
            "bars": {"t": {"size": g["bx"]["size"], "spacing": g["bx"]["spacing"], "As": g["bx"]["As"]},
                     "l": {"size": g["bl"]["size"], "n": g["bl"]["n"], "As": g["bl"]["As"]}},
            "weights": {"footing": g["Wf"], "soil": g["Ws"]},
            "pressure": _pressure_view(g, gov), "qall": _allowable(g, False),
            "service": _svc_public(svc), "strength": _str_public(stg), **res}


def design_wall(model: dict, count=1) -> list:
    """Width (to 3 in) for bearing and stability, then the least thickness (2 in steps) and bars for
    strength. Straight transverse bars are tried first, then standard hooks."""
    m = dict(model or {})
    g0 = _normalize_wall(dict(m, width=40))
    if not g0["loads"]:
        raise DesignError("Enter the wall loads first.")
    out, fallback = [], None
    for h in range(10, 49, 2):
        trial = dict(m, thickness=h, bars={"size": "#4", "spacing": 12})
        w = max(1.0, math.ceil((2 * abs(g0["xc"]) + g0["tw"] / 12 + 1 / 3) / 0.25 - 1e-9) * 0.25)
        found = None
        while w <= 40:
            try:
                gg = _normalize_wall(dict(trial, width=w))
            except DesignError:
                w += 0.25
                continue
            chk = []
            _service_checks(gg, [_service(gg, c) for c in _combo_sets(gg)[0]], chk, Steps())
            if all(c["ok"] for c in chk):
                found = w
                break
            w += 0.25
        if not found:
            continue
        trial["width"] = found
        lsize = "#4" if found < 4 else "#5"
        db, ab = bar(lsize)
        n = max(2, math.ceil(as_min_ratio(g0["fy"]) * found * 12 * h / ab - 1e-9),
                math.ceil((found * 12 - 2 * g0["cover"] - db) / min(5 * h, 18.0) - 1e-9) + 1)
        trial["long"] = {"size": lsize, "n": int(n)}
        best = flagged = None
        for hooks in ([True] if g0["hooks"] else [False, True]):
            for size in ("#4", "#5", "#6"):
                for s in (18, 16, 12, 10, 8, 6):
                    if s > min(3 * h, 18):
                        continue
                    t2 = dict(trial, bars={"size": size, "spacing": s}, hooks=hooks)
                    try:
                        r = analyze_wall(t2)
                    except DesignError:
                        continue
                    if r["ok"]:
                        best = (t2, r)
                        break
                    if flagged is None and all(c["ok"] for c in r["checks"] if not c["name"].startswith("Development")):
                        flagged = (t2, r)
                if best:
                    break
            if best:
                break
        for pick in (best, flagged):
            if not pick:
                continue
            t2, r = pick
            opt = {"width": found, "thickness": h, "bars": t2["bars"], "long": t2["long"], "hooks": bool(t2.get("hooks")) and bool(best),
                   "ok": pick is best, "volume": round(found * h / 12 / 27, 4), "max_dcr": round(r["max_dcr"], 3),
                   "governing": r["governing"], "qmax": round(r["pressure"]["qmax"] * 1000) if r["pressure"] else None,
                   "note": "" if pick is best else "Transverse bars cannot be developed in this projection; widen the footing or "
                                                   "design it as plain concrete."}
            if pick is best:
                out.append(opt)
            elif fallback is None:
                fallback = opt
            break
        if out:
            break
    if not out and fallback:
        out.append(fallback)
    return out
