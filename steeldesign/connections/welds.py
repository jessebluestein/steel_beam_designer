"""Fillet welds, AISC 360-22 Section J2, and eccentric weld groups (AISC Manual Part 8).

Units: kip, inch, ksi. Weld size D is in sixteenths of an inch in Manual notation;
here weld size w is given in inches.
"""
from __future__ import annotations

import math

import numpy as np

from ..common import DesignError, num, check, summarize
from .bolts import _ic_solve

PHI_WELD = 0.75

# Table J2.4 minimum fillet weld size by thinner part joined (in)
def min_fillet(t_thin: float) -> float:
    if t_thin <= 0.25:
        return 1 / 8
    if t_thin <= 0.5:
        return 3 / 16
    if t_thin <= 0.75:
        return 1 / 4
    return 5 / 16


def max_fillet(t_edge: float) -> float:
    """J2.2b maximum size along the edge of a part."""
    return t_edge if t_edge < 0.25 else t_edge - 1 / 16


def fillet_strength(w: float, FEXX: float = 70.0, theta_deg: float = 0.0, directional=True) -> float:
    """phi*Rn per inch of fillet weld, Eq. J2-4 / J2-5."""
    Fnw = 0.60 * FEXX
    if directional:
        Fnw *= 1.0 + 0.50 * math.sin(math.radians(theta_deg)) ** 1.5
    return PHI_WELD * Fnw * 0.7071 * w


def base_metal_shear(t, Fy, Fu):
    """phi*Rn per inch for base metal at a fillet weld (shear yielding and rupture, J4.2)."""
    return min(1.0 * 0.6 * Fy * t, 0.75 * 0.6 * Fu * t)


def min_thickness_for_weld(w, FEXX, Fu, sides=2):
    """Manual Part 9: minimum base-metal thickness to match the weld rupture strength."""
    return sides * 0.6 * FEXX * 0.7071 * w / (0.6 * Fu) / sides if sides else 0.0


def weld_lines(shape: str, b: float, d: float):
    """Weld line segments ((x1,y1),(x2,y2)) for common patterns.

    shape: 'line' (one vertical line of length d), 'two_vertical' (||, gap b),
    'two_horizontal' (=), 'C' (|_ _ with returns), 'L', 'box'.
    """
    h = d / 2
    if shape == "line":
        return [((0, -h), (0, h))]
    if shape == "two_vertical":
        return [((-b / 2, -h), (-b / 2, h)), ((b / 2, -h), (b / 2, h))]
    if shape == "two_horizontal":
        return [((0, -h), (b, -h)), ((0, h), (b, h))]
    if shape == "C":
        return [((0, -h), (0, h)), ((0, h), (b, h)), ((0, -h), (b, -h))]
    if shape == "L":
        return [((0, -h), (0, h)), ((0, -h), (b, -h))]
    if shape == "box":
        return [((0, -h), (0, h)), ((b, -h), (b, h)), ((0, h), (b, h)), ((0, -h), (b, -h))]
    raise DesignError(f"Unknown weld pattern '{shape}'.")


def _discretize(lines, n_per_in=4, nmin=20):
    mids, lens, dirs = [], [], []
    for (x1, y1), (x2, y2) in lines:
        L = math.hypot(x2 - x1, y2 - y1)
        if L <= 0:
            continue
        n = max(nmin, int(L * n_per_in))
        ux, uy = (x2 - x1) / L, (y2 - y1) / L
        for i in range(n):
            t = (i + 0.5) / n
            mids.append((x1 + (x2 - x1) * t, y1 + (y2 - y1) * t))
            lens.append(L / n)
            dirs.append((ux, uy))
    return np.array(mids), np.array(lens), np.array(dirs)


def weld_group_strength(lines, ex, angle_deg=0.0, w=0.25, FEXX=70.0, method="IC"):
    """Nominal strength Rn (kip, without phi) of a weld group with load at eccentricity ex
    (in, horizontal, from the weld group centroid) and angle from vertical.

    IC method: AISC Manual Part 8 (load-deformation relations of Lesik and Kennedy).
    Returns (Rn, info).
    """
    mids, lens, dirs = _discretize(lines)
    if len(mids) == 0:
        raise DesignError("The weld group has no length.")
    Ltot = float(lens.sum())
    Aw_per_len = 0.7071 * w
    c = (mids * lens[:, None]).sum(axis=0) / Ltot
    th = math.radians(angle_deg)
    u = np.array([math.sin(th), -math.cos(th)])

    def elem_theta(t):
        # angle between element force direction t and the weld axis (deg)
        cosang = np.abs((t * dirs).sum(axis=1)).clip(0, 1)
        return np.degrees(np.arccos(cosang))

    if method == "elastic":
        p = mids - c
        Ix = float((lens * p[:, 1] ** 2).sum())
        Iy = float((lens * p[:, 0] ** 2).sum())
        Ip = Ix + Iy
        M = ex * u[1]
        fx = u[0] / Ltot - M * p[:, 1] / Ip
        fy = u[1] / Ltot + M * p[:, 0] / Ip
        fmax = float(np.max(np.hypot(fx, fy)))           # kip/in per kip of load
        Rn = 0.60 * FEXX * Aw_per_len / fmax
        return Rn, {"Ltot": Ltot, "centroid": c.tolist(), "method": "elastic"}

    if abs(ex) < 1e-6:
        # translation: all elements move together; the least ductile element limits deformation
        t = np.tile(-u, (len(mids), 1))
        theta = elem_theta(t)
        du = np.minimum(1.087 * (theta + 6) ** -0.65 * w, 0.17 * w)
        dm = 0.209 * (theta + 2) ** -0.32 * w
        D = du.min()
        pr = np.clip(D / dm, 0, None)
        fp = np.where(pr < 1.0 / 0.9 * 1.9, (pr * (1.9 - 0.9 * pr)).clip(0, None) ** 0.3, 0)
        R = 0.60 * FEXX * (1 + 0.5 * np.sin(np.radians(theta)) ** 1.5) * fp * Aw_per_len * lens
        return float(R.sum()), {"Ltot": Ltot, "centroid": c.tolist(), "method": "IC"}

    def resist(O, p, s):
        r = mids - c - O
        d = np.hypot(r[:, 0], r[:, 1])
        t = s * np.stack([-r[:, 1], r[:, 0]], axis=1) / np.where(d > 0, d, 1)[:, None]
        theta = elem_theta(t)
        du = np.minimum(1.087 * (theta + 6) ** -0.65 * w, 0.17 * w)
        dm = 0.209 * (theta + 2) ** -0.32 * w
        k = int(np.argmin(du / np.where(d > 0, d, 1e-9)))
        delta = d * du[k] / d[k]
        pr = delta / dm
        fp = (pr * (1.9 - 0.9 * pr)).clip(0, None) ** 0.3
        R = 0.60 * FEXX * (1 + 0.5 * np.sin(np.radians(theta)) ** 1.5) * fp * Aw_per_len * lens
        return R, t, d

    pts = mids
    P, O = _ic_solve(pts - (pts.mean(axis=0) - c), ex, angle_deg, resist)
    return float(P), {"Ltot": Ltot, "centroid": c.tolist(), "IC": O.tolist(), "method": "IC"}


def weld_group(model: dict) -> dict:
    """Stand-alone weld group check.

    model: {pattern, b, d, w, FEXX, ex, angle, Pu, method, t_base, Fy_base, Fu_base}
    """
    pattern = model.get("pattern") or "two_vertical"
    b = num(model.get("b"), "Weld width b", 0, 100, default=4.0)
    d = num(model.get("d"), "Weld length d", 0.25, 200, default=8.0)
    w = num(model.get("w"), "Weld size", 0.0625, 1.5, default=0.25)
    FEXX = num(model.get("FEXX"), "FEXX", 60, 120, default=70)
    ex = num(model.get("ex"), "Eccentricity", -200, 200, default=0.0)
    ang = num(model.get("angle"), "Load angle", 0, 90, default=0.0)
    Pu = num(model.get("Pu"), "Pu", 0, 1e5, default=0.0)
    method = model.get("method") or "IC"
    lines = weld_lines(pattern, b, d)
    Rn, info = weld_group_strength(lines, ex, ang, w, FEXX, method)
    Rn_el, _ = weld_group_strength(lines, ex, ang, w, FEXX, "elastic")
    phiRn = PHI_WELD * Rn
    D16 = w * 16
    C = Rn / (0.6 * FEXX * 0.7071 / 16 * D16 * d) if d > 0 else 0
    checks = [check("Weld group strength", Pu, phiRn,
                    ref="AISC Manual Part 8 (" + ("IC method" if method == "IC" else "elastic method") + ")",
                    unit="kip")]
    t_base = model.get("t_base")
    if t_base not in (None, ""):
        t = num(t_base, "Base metal thickness", 0.05, 6)
        Fy = num(model.get("Fy_base"), "Base Fy", 30, 100, default=50)
        Fu = num(model.get("Fu_base"), "Base Fu", 50, 120, default=65)
        tmin = 0.6 * FEXX * 0.7071 * w / (0.6 * Fu)
        checks.append({"name": "Base metal thickness for weld rupture (one side)", "demand": round(t, 4),
                       "capacity": round(tmin, 4), "unit": "in", "dcr": None, "ok": t >= tmin - 1e-9,
                       "ref": "AISC Manual Part 9, Eq. 9-2", "note": "", "kind": "min"})
        checks.append({"name": "Minimum fillet size (Table J2.4)", "demand": round(w, 4),
                       "capacity": round(min_fillet(t), 4), "unit": "in", "dcr": None,
                       "ok": w >= min_fillet(t) - 1e-9, "ref": "AISC 360-22 Table J2.4", "note": "",
                       "kind": "min"})
    sm = summarize(checks)
    return {"ok": sm["ok"], "max_dcr": sm["max_dcr"], "phiRn": phiRn, "Rn": Rn, "phiRn_elastic": PHI_WELD * Rn_el,
            "C": C, "info": info, "lines": [[list(a), list(bb)] for a, bb in lines], "checks": checks}
