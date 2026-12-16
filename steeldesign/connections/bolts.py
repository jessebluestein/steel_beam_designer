"""High-strength bolts, AISC 360-22 Section J3, and eccentric bolt groups (AISC Manual Part 7).

Units: kip, inch, ksi.
"""
from __future__ import annotations

import math

import numpy as np

from ..common import DesignError

PHI_BOLT = 0.75

# Table J3.2 nominal stresses (ksi)
BOLT_GRADES = {
    "A325": {"group": "A", "Fnt": 90.0, "Fnv_N": 54.0, "Fnv_X": 68.0, "label": "Group A (F3125 A325)"},
    "A490": {"group": "B", "Fnt": 113.0, "Fnv_N": 68.0, "Fnv_X": 84.0, "label": "Group B (F3125 A490)"},
    "A307": {"group": "-", "Fnt": 45.0, "Fnv_N": 27.0, "Fnv_X": 27.0, "label": "A307 Gr. A"},
}

# Table J3.1 minimum bolt pretension (kip)
PRETENSION = {
    "A": {0.5: 12, 0.625: 19, 0.75: 28, 0.875: 39, 1.0: 51, 1.125: 64, 1.25: 81, 1.375: 97, 1.5: 118},
    "B": {0.5: 15, 0.625: 24, 0.75: 35, 0.875: 49, 1.0: 64, 1.125: 80, 1.25: 102, 1.375: 121, 1.5: 148},
}

# Table J3.4 minimum edge distance (in) from center of standard hole
MIN_EDGE = {0.5: 0.75, 0.625: 0.875, 0.75: 1.0, 0.875: 1.125, 1.0: 1.25, 1.125: 1.5, 1.25: 1.625}

DIAMETERS = [0.5, 0.625, 0.75, 0.875, 1.0, 1.125, 1.25, 1.375, 1.5]


def hole_dia(db: float, kind: str = "STD") -> float:
    """Nominal hole dimension across the direction of load, Table J3.3 (in)."""
    if kind in ("STD", "SSL", "LSL"):
        return db + (1 / 16 if db < 1.0 else 1 / 8)
    if kind == "OVS":
        table = {0.5: 0.625, 0.625: 0.8125, 0.75: 0.9375, 0.875: 1.0625, 1.0: 1.25}
        return table.get(db, db + 5 / 16)
    raise DesignError(f"Unknown hole type '{kind}'.")


def slot_length(db: float, kind: str) -> float:
    """Slot length along the slot (in), Table J3.3."""
    if kind == "SSL":
        table = {0.5: 0.6875, 0.625: 0.875, 0.75: 1.0, 0.875: 1.125, 1.0: 1.3125}
        return table.get(db, db + 3 / 8)
    if kind == "LSL":
        return 2.5 * db
    return hole_dia(db, kind)


def min_edge(db: float) -> float:
    return MIN_EDGE.get(round(db, 4), 1.25 * db)


def bolt_area(db: float) -> float:
    return math.pi * db ** 2 / 4


def shear_strength(db: float, grade: str = "A325", threads: str = "N", planes: int = 1) -> float:
    """phi*Rn per bolt for shear, Eq. J3-1."""
    g = BOLT_GRADES.get(grade)
    if g is None:
        raise DesignError(f"Unknown bolt grade '{grade}'.")
    Fnv = g["Fnv_X"] if threads == "X" else g["Fnv_N"]
    return PHI_BOLT * Fnv * bolt_area(db) * planes


def tension_strength(db: float, grade: str = "A325") -> float:
    return PHI_BOLT * BOLT_GRADES[grade]["Fnt"] * bolt_area(db)


def combined_tension_strength(db, grade, threads, frv):
    """phi*Rn for tension with shear stress frv (ksi), Eq. J3-2 and J3-3a."""
    g = BOLT_GRADES[grade]
    Fnt = g["Fnt"]
    Fnv = g["Fnv_X"] if threads == "X" else g["Fnv_N"]
    Fpnt = min(Fnt, 1.3 * Fnt - Fnt / (PHI_BOLT * Fnv) * frv)
    return PHI_BOLT * max(Fpnt, 0.0) * bolt_area(db)


def bearing_strength(db, t, Fu, lc, deformation=True):
    """phi*Rn for bearing and tearout at one bolt hole, Eq. J3-6a / J3-6c."""
    if deformation:
        bear = 2.4 * db * t * Fu
        tear = 1.2 * lc * t * Fu
    else:
        bear = 3.0 * db * t * Fu
        tear = 1.5 * lc * t * Fu
    return PHI_BOLT * min(bear, tear), ("bearing" if bear <= tear else "tearout")


def slip_strength(db, grade="A325", surface="A", holes="STD", planes=1, fillers=0):
    """phi*Rn for slip resistance per bolt, Eq. J3-4."""
    g = BOLT_GRADES[grade]["group"]
    if g not in PRETENSION:
        raise DesignError("A307 bolts cannot be slip-critical.")
    Tb = PRETENSION[g].get(round(db, 4))
    if Tb is None:
        raise DesignError("Bolt diameter not in Table J3.1.")
    mu = 0.30 if surface == "A" else 0.50
    hf = 1.0 if fillers <= 1 else 0.85
    phi = {"STD": 1.0, "SSL": 1.0, "OVS": 0.85, "LSL": 0.70}[holes]
    return phi * mu * 1.13 * hf * Tb * planes


# --------------------------------------------------------------------------- #
# eccentric bolt groups
# --------------------------------------------------------------------------- #
def grid(nrows, ncols, s=3.0, g=3.0):
    """Bolt coordinates (in) for a rectangular pattern centered at the origin."""
    ys = [(i - (nrows - 1) / 2) * s for i in range(nrows)]
    xs = [(j - (ncols - 1) / 2) * g for j in range(ncols)]
    return [(x, y) for x in xs for y in ys]


def _ic_solve(pts, ex, angle_deg, resist, init_scale=1.0):
    """Generic instantaneous center solver.

    pts: (n,2) element locations; resist(O) -> (forces (n,), tangential dirs (n,2), d (n,)) given IC O.
    Load P acts through (ex, 0) relative to the group centroid, in direction angle_deg measured
    from vertical (downward). Returns (P_ult, IC).
    """
    c = pts.mean(axis=0)
    p = pts - c
    th = math.radians(angle_deg)
    u = np.array([math.sin(th), -math.cos(th)])       # load direction
    Q = np.array([ex, 0.0])                             # a point on the load line
    # perpendicular distance from centroid to load line
    e_perp = abs(Q[0] * u[1] - Q[1] * u[0])
    n_vec = np.array([-u[1], u[0]])
    side = np.sign(np.dot(Q, n_vec)) or 1.0

    def resid(O):
        r = Q - O
        arm = r[0] * u[1] - r[1] * u[0]               # cross(Q-O, u)
        R, t, d = resist(O, p, -np.sign(arm) or 1.0)
        Mres = np.sum(R * d)
        P = Mres / abs(arm) if abs(arm) > 1e-12 else 0.0
        F = (R[:, None] * t).sum(axis=0) + P * u
        return F, P

    # elastic estimate of IC location
    Ip = float(np.sum(p[:, 0] ** 2 + p[:, 1] ** 2))
    r0 = Ip / (len(p) * max(e_perp, 1e-9))
    O = -side * n_vec * r0
    scale = max(1.0, np.max(np.abs(p))) * init_scale
    for _ in range(80):
        F, P = resid(O)
        if np.linalg.norm(F) < 1e-7 * max(P, 1e-9):
            break
        J = np.zeros((2, 2))
        h = 1e-6 * scale
        for k in range(2):
            dO = np.zeros(2)
            dO[k] = h
            Fk, _ = resid(O + dO)
            J[:, k] = (Fk - F) / h
        try:
            step = np.linalg.solve(J, -F)
        except np.linalg.LinAlgError:
            break
        lim = 0.5 * (np.linalg.norm(O) + scale)
        nrm = np.linalg.norm(step)
        if nrm > lim:
            step *= lim / nrm
        O = O + step
    F, P = resid(O)
    return P, O + c


def bolt_group_C(pts, ex, angle_deg=0.0, method="IC"):
    """Coefficient C such that phi*Rn = C * phi*rn (AISC Manual Part 7).

    pts: list of (x, y) in inches. ex: horizontal eccentricity of the load from the bolt
    group centroid (in). angle_deg: load angle from vertical.
    """
    pts = np.asarray(pts, dtype=float)
    n = len(pts)
    if n == 0:
        raise DesignError("The bolt group has no bolts.")
    if method == "elastic":
        return _elastic_C(pts, ex, angle_deg)
    if abs(ex) < 1e-6:
        return float(n), None
    Rult, dmax = 1.0, 0.34

    def resist(O, p, s):
        r = p - O
        d = np.hypot(r[:, 0], r[:, 1])
        dm = d.max()
        delta = dmax * d / dm
        R = Rult * (1 - np.exp(-10 * delta)) ** 0.55
        t = s * np.stack([-r[:, 1], r[:, 0]], axis=1) / np.where(d > 0, d, 1)[:, None]
        return R, t, d

    P, O = _ic_solve(pts, ex, angle_deg, resist)
    # concentric strength is the upper bound
    return float(min(P / Rult, n)), O.tolist()


def _elastic_C(pts, ex, angle_deg):
    c = pts.mean(axis=0)
    p = pts - c
    n = len(p)
    th = math.radians(angle_deg)
    ux, uy = math.sin(th), -math.cos(th)
    Ip = float(np.sum(p[:, 0] ** 2 + p[:, 1] ** 2))
    # moment of a unit load through (ex, 0) about the centroid
    M = ex * uy - 0.0 * ux
    rx = ux / n - M * p[:, 1] / Ip if Ip > 0 else np.full(n, ux / n)
    ry = uy / n + M * p[:, 0] / Ip if Ip > 0 else np.full(n, uy / n)
    rmax = float(np.max(np.hypot(rx, ry)))
    return 1.0 / rmax, None


def bolt_group(model: dict) -> dict:
    """Stand-alone eccentric bolt group check.

    model: {nrows, ncols, s, g, db, grade, threads, ex, angle, Pu, method, planes,
            t_ply, Fu_ply} (in, kip, ksi)
    """
    from ..common import num, check, summarize
    nr = int(num(model.get("nrows"), "Rows", 1, 30, default=3))
    nc = int(num(model.get("ncols"), "Columns", 1, 10, default=1))
    s = num(model.get("s"), "Row spacing", 0.5, 24, default=3.0)
    g = num(model.get("g"), "Column gage", 0.5, 24, default=3.0)
    db = num(model.get("db"), "Bolt diameter", 0.25, 2, default=0.75)
    grade = model.get("grade") or "A325"
    threads = model.get("threads") or "N"
    ex = num(model.get("ex"), "Eccentricity", -200, 200, default=0.0)
    ang = num(model.get("angle"), "Load angle", 0, 90, default=0.0)
    Pu = num(model.get("Pu"), "Pu", 0, 1e5, default=0.0)
    planes = int(num(model.get("planes"), "Shear planes", 1, 2, default=1))
    method = model.get("method") or "IC"
    pts = grid(nr, nc, s, g)
    C, ic = bolt_group_C(pts, ex, ang, method)
    C_el, _ = bolt_group_C(pts, ex, ang, "elastic")
    rn = shear_strength(db, grade, threads, planes)
    bear = None
    t_ply = model.get("t_ply")
    if t_ply not in (None, ""):
        t = num(t_ply, "Ply thickness", 0.05, 6)
        Fu = num(model.get("Fu_ply"), "Ply Fu", 30, 120, default=58)
        bear, _ = bearing_strength(db, t, Fu, s - hole_dia(db))
        le = model.get("le")
        if le not in (None, ""):
            # end bolts: clear distance to the edge in the direction of load (J3.11).
            # Applied to every bolt in the group, which is conservative for eccentric loads.
            le = num(le, "Edge distance", 0.5, 12)
            bear_edge, _ = bearing_strength(db, t, Fu, le - hole_dia(db) / 2)
            bear = min(bear, bear_edge)
    rn_use = min(rn, bear) if bear else rn
    phiRn = C * rn_use
    checks = [check("Bolt group strength", Pu, phiRn, ref="AISC Manual Part 7 (IC method)" if method == "IC" else "AISC Manual Part 7 (elastic)", unit="kip")]
    sm = summarize(checks)
    return {"ok": sm["ok"], "max_dcr": sm["max_dcr"], "C": C, "C_elastic": C_el, "IC": ic,
            "phi_rn": rn_use, "phi_rn_shear": rn, "phi_rn_bearing": bear, "phiRn": phiRn,
            "bolts": [list(pt) for pt in pts], "checks": checks, "n": len(pts)}
