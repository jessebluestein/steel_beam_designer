"""Beam analysis (direct stiffness FE) and AISC 360-22 LRFD design checks.

Generalized from the validated Steel Beam Designer engine (W-shapes) to any shape in
steeldesign.members: W, HP, M, S, C, MC, WT, HSS, round HSS and pipe, bent about either axis.

Public entry points
    analyze(model)          results dict (JSON-serializable)
    design(model, ...)      lightest passing shapes
    from_project_beam(beam, project)   convert a beam saved by the app to a model

Input units: ft, kip, klf, kip-ft. Internal: inch, kip.
Sign convention: loads positive downward; sagging moment positive (top flange in
compression); deflection reported positive downward.
"""
from __future__ import annotations

import itertools
import math

import numpy as np

from . import shapes as shapedb
from .combos import LOAD_TYPES, service_combos, strength_combos, transient_combos
from .common import E as E_STEEL, G as G_STEEL, DesignError
from .members import CHANNELS, I_SHAPES, PHI_B, TEES, Member

TOL = 1e-6  # ft

DEFAULT_SETTINGS = {
    "pattern": ["L"],
    "L_companion": 1.0,
    "SDS": 1.0,
    "seismic_factor": "rho",
    "rho": 1.3,
    "omega0": 2.5,
    "snow_service_factor": 0.7,
    "defl_limit_LL": 360,
    "defl_limit_TL": 240,
    "shear_deformation": False,
    "use_Cb": True,
    "mesh": 600,
    "axis": "x",            # bending axis: x (strong) or y (weak)
    "bearing_support": 3.5,  # in, bearing length at supports for J10 checks
    "bearing_point": 3.5,    # in, bearing length under point loads
    "check_web": True,       # run J10 web local yielding / crippling
    "orientation": "stem_down",  # tees: stem_down (flange on top) or stem_up
}

BEAM_FAMILIES = ("W", "HP", "M", "S", "C", "MC", "WT", "MT", "ST", "HSS", "HSSR", "PIPE")


def _num(v, label, lo=None, hi=None):
    try:
        x = float(v)
    except (TypeError, ValueError):
        raise DesignError(f"{label} must be a number.")
    if not math.isfinite(x):
        raise DesignError(f"{label} must be a finite number.")
    if lo is not None and x < lo:
        raise DesignError(f"{label} must be at least {lo:g}.")
    if hi is not None and x > hi:
        raise DesignError(f"{label} must be at most {hi:g}.")
    return x


# --------------------------------------------------------------------------- #
# project-file conversion (format saved by the app)
# --------------------------------------------------------------------------- #
def from_project_beam(beam: dict, project: dict | None = None, date: str = "") -> dict:
    """Convert a beam as stored in the project file (dist/points, psf x trib) to a model."""
    project = project or {}
    n = lambda v: 0.0 if v in ("", None) else float(v)
    dist = []
    for d in beam.get("dist", []) or []:
        psf = d.get("unit") == "psf"
        k = n(d.get("trib")) / 1000 if psf else 1.0
        w1 = n(d.get("w1")) * k
        w2 = w1 if d.get("w2") in ("", None) else n(d["w2"]) * k
        note = d.get("desc") or ""
        if psf:
            note = f"{d.get('w1')} psf x {d.get('trib')} ft" + (f", {note}" if note else "")
        dist.append({"type": d.get("type", "D"), "x1": d.get("x1", 0), "x2": d.get("x2", beam.get("length")),
                     "w1": w1, "w2": w2, "desc": note})
    points = [{"type": p.get("type", "D"), "x": p.get("x"), "P": n(p.get("P")), "M": n(p.get("M")),
               "desc": p.get("desc") or ""} for p in beam.get("points", []) or []]
    return {
        "name": beam.get("name"), "level": beam.get("level"), "date": date,
        "project": project.get("project"), "firm": project.get("firm"), "engineer": project.get("engineer"),
        "shape": beam.get("shape", "W12x26"), "grade": beam.get("grade") or None, "Fy": beam.get("Fy"),
        "length": beam.get("length"), "self_weight": beam.get("self_weight", True),
        "supports": beam.get("supports") or [], "dist_loads": dist, "point_loads": points,
        "bracing": beam.get("bracing"), "settings": {**DEFAULT_SETTINGS, **(beam.get("settings") or {})},
    }


# --------------------------------------------------------------------------- #
# input handling
# --------------------------------------------------------------------------- #
def normalize(model: dict) -> dict:
    """Validate the raw model and fill defaults. Returns a clean copy."""
    if "dist" in model or "points" in model:
        model = from_project_beam(model)
    L = _num(model.get("length"), "Beam length", 0.5, 400)
    m = {
        "name": str(model.get("name") or "Beam"),
        "project": str(model.get("project") or ""),
        "level": str(model.get("level") or ""),
        "firm": str(model.get("firm") or ""),
        "engineer": str(model.get("engineer") or ""),
        "date": str(model.get("date") or ""),
        "shape": str(model.get("shape") or "W12x26"),
        "grade": model.get("grade") or None,
        "Fy": model.get("Fy"),
        "length": L,
        "self_weight": bool(model.get("self_weight", True)),
    }
    sup = []
    sup_in = model.get("supports")
    if sup_in is None:                       # not given at all: simple span
        sup_in = [{"x": 0, "type": "pin"}, {"x": L, "type": "pin"}]
    for i, s in enumerate(sup_in):
        x = _num(s.get("x"), f"Support {i + 1} location", 0, L)
        t = str(s.get("type") or "pin").lower()
        if t in ("fix", "fixed"):
            t = "fixed"
        elif t in ("pin", "pinned", "roller"):
            t = "pin"
        else:
            raise DesignError(f"Support {i + 1}: type must be pin or fixed.")
        if t == "fixed" and not (x < TOL or x > L - TOL):
            raise DesignError("Fixed supports are only allowed at the beam ends.")
        sup.append({"x": x, "type": t})
    sup.sort(key=lambda s: s["x"])
    for a, b in zip(sup, sup[1:]):
        if b["x"] - a["x"] < 0.01:
            raise DesignError("Two supports are at the same location.")
    n_pin = sum(s["type"] == "pin" for s in sup)
    n_fix = sum(s["type"] == "fixed" for s in sup)
    if n_fix == 0 and n_pin < 2:
        raise DesignError("The beam is unstable: provide two pinned supports or one fixed support.")
    m["supports"] = sup

    pls = []
    for i, p in enumerate(model.get("point_loads") or []):
        t = str(p.get("type") or "D")
        if t not in LOAD_TYPES:
            raise DesignError(f"Point load {i + 1}: unknown load type '{t}'.")
        P = _num(p.get("P") or 0, f"Point load {i + 1} magnitude")
        M = _num(p.get("M") or 0, f"Point load {i + 1} moment")
        if P == 0 and M == 0:
            continue
        pls.append({"x": _num(p.get("x"), f"Point load {i + 1} location", 0, L),
                    "P": P, "M": M, "type": t, "desc": str(p.get("desc") or "")})
    m["point_loads"] = pls

    dls = []
    for i, d in enumerate(model.get("dist_loads") or []):
        t = str(d.get("type") or "D")
        if t not in LOAD_TYPES:
            raise DesignError(f"Distributed load {i + 1}: unknown load type '{t}'.")
        x1 = _num(d.get("x1", 0) if d.get("x1") not in ("", None) else 0, f"Distributed load {i + 1} start", 0, L)
        x2 = _num(d.get("x2", L) if d.get("x2") not in ("", None) else L, f"Distributed load {i + 1} end", 0, L)
        if x2 - x1 < 0.01:
            raise DesignError(f"Distributed load {i + 1}: end must be past start.")
        w1 = _num(d.get("w1") or 0, f"Distributed load {i + 1} start magnitude")
        w2 = _num(d.get("w2") if d.get("w2") not in ("", None) else w1, f"Distributed load {i + 1} end magnitude")
        if w1 == 0 and w2 == 0:
            continue
        dls.append({"x1": x1, "x2": x2, "w1": w1, "w2": w2, "type": t, "desc": str(d.get("desc") or "")})
    m["dist_loads"] = dls

    br = model.get("bracing") or {}
    m["bracing"] = {}
    for fl in ("top", "bottom"):
        b = br.get(fl) or {}
        mode = str(b.get("mode") or ("continuous" if fl == "top" else "supports"))
        pts = []
        if mode == "spacing":
            sp = _num(b.get("spacing"), f"{fl.title()} flange brace spacing", 0.25, L)
            n = int(math.floor(L / sp + 1e-9))
            pts = [k * sp for k in range(0, n + 1)]
        elif mode == "points":
            raw = b.get("points") or []
            if isinstance(raw, str):
                raw = [r for r in raw.replace(";", ",").split(",") if r.strip()]
            pts = [_num(x, f"{fl.title()} flange brace location", 0, L) for x in raw]
        elif mode not in ("continuous", "supports"):
            raise DesignError(f"Unknown bracing mode '{mode}'.")
        m["bracing"][fl] = {"mode": mode, "points": sorted(set(round(p, 6) for p in pts)),
                            "spacing": b.get("spacing")}

    st = dict(DEFAULT_SETTINGS)
    st.update({k: v for k, v in (model.get("settings") or {}).items() if k in DEFAULT_SETTINGS})
    st["pattern"] = [t for t in (st["pattern"] or []) if t in LOAD_TYPES]
    for k in ("L_companion", "SDS", "rho", "omega0", "snow_service_factor",
              "defl_limit_LL", "defl_limit_TL", "bearing_support", "bearing_point"):
        st[k] = _num(st[k], k, 0)
    st["mesh"] = int(min(max(_num(st["mesh"], "mesh", 50), 50), 2000))
    st["axis"] = "y" if str(st.get("axis")).lower() == "y" else "x"
    for k in ("shear_deformation", "use_Cb", "check_web"):
        st[k] = bool(st[k])
    m["settings"] = st
    return m


# --------------------------------------------------------------------------- #
# finite element model
# --------------------------------------------------------------------------- #
def _unique_sorted(vals, tol=TOL):
    out = []
    for v in sorted(vals):
        if not out or v - out[-1] > tol:
            out.append(v)
    return out


def _mesh(m: dict) -> np.ndarray:
    L = m["length"]
    keys = [0.0, L] + [s["x"] for s in m["supports"]] + [p["x"] for p in m["point_loads"]]
    for d in m["dist_loads"]:
        keys += [d["x1"], d["x2"]]
    for fl in ("top", "bottom"):
        keys += m["bracing"][fl]["points"]
    keys = _unique_sorted([min(max(k, 0.0), L) for k in keys])
    dx = L / m["settings"]["mesh"]
    xs = [keys[0]]
    for a, b in zip(keys, keys[1:]):
        n = max(1, int(math.ceil((b - a) / dx - 1e-9)))
        xs.extend(a + (b - a) * (k / n) for k in range(1, n + 1))
    return np.array(xs)


def _span_bounds(m: dict) -> list:
    return _unique_sorted([0.0, m["length"]] + [s["x"] for s in m["supports"]])


def _solve(K, F, free):
    Kff = K[np.ix_(free, free)]
    try:
        u = np.linalg.solve(Kff, F[free])
    except np.linalg.LinAlgError:
        raise DesignError("The beam is unstable with the supports provided.")
    if not np.all(np.isfinite(u)):
        raise DesignError("The beam is unstable with the supports provided.")
    return u


class _FE:
    """Meshed beam with unit results for every base load case."""

    def __init__(self, m: dict, mem: Member):
        self.m, self.mem = m, mem
        axis = m["settings"]["axis"]
        I = mem.Ix if axis == "x" else mem.Iy
        x = _mesh(m) * 12.0
        self.x = x
        nn = len(x)
        ne = nn - 1
        self.nn, self.ne = nn, ne
        le = np.diff(x)
        self.le = le
        EI = E_STEEL * I
        phi = np.zeros(ne)
        if m["settings"]["shear_deformation"]:
            Aw = mem.shear(axis)["Aw"]
            phi = 12 * EI / (G_STEEL * Aw * le ** 2)
        k = np.zeros((ne, 4, 4))
        c = EI / ((1 + phi) * le ** 3)
        k[:, 0, 0] = k[:, 2, 2] = 12 * c
        k[:, 0, 2] = k[:, 2, 0] = -12 * c
        k[:, 0, 1] = k[:, 1, 0] = k[:, 0, 3] = k[:, 3, 0] = 6 * c * le
        k[:, 1, 2] = k[:, 2, 1] = k[:, 2, 3] = k[:, 3, 2] = -6 * c * le
        k[:, 1, 1] = k[:, 3, 3] = (4 + phi) * c * le ** 2
        k[:, 1, 3] = k[:, 3, 1] = (2 - phi) * c * le ** 2
        self.ke = k
        K = np.zeros((2 * nn, 2 * nn))
        for e in range(ne):
            K[2 * e: 2 * e + 4, 2 * e: 2 * e + 4] += k[e]
        self.K = K

        restrained = []
        self.sup_nodes = []
        for s in m["supports"]:
            i = int(np.argmin(np.abs(x - s["x"] * 12)))
            self.sup_nodes.append(i)
            restrained.append(2 * i)
            if s["type"] == "fixed":
                restrained.append(2 * i + 1)
        rs = set(restrained)
        self.free = np.array([d for d in range(2 * nn) if d not in rs])

        self.bounds = _span_bounds(m)
        self.nspans = len(self.bounds) - 1
        mid = (x[:-1] + x[1:]) / 2 / 12
        self.el_span = np.clip(np.searchsorted(self.bounds, mid) - 1, 0, self.nspans - 1)
        sup_x = [s["x"] for s in m["supports"]]
        self.span_cant = []
        for i in range(self.nspans):
            a, b = self.bounds[i], self.bounds[i + 1]
            a_sup = any(abs(a - sx) < TOL for sx in sup_x)
            b_sup = any(abs(b - sx) < TOL for sx in sup_x)
            self.span_cant.append(not (a_sup and b_sup))
        self._build_cases()
        self._solve_cases()

    def _build_cases(self):
        m, x, le = self.m, self.x, self.le
        pattern = set(m["settings"]["pattern"])
        dls = list(m["dist_loads"])
        if m["self_weight"]:
            w = self.mem.W / 1000.0
            dls.append({"x1": 0.0, "x2": m["length"], "w1": w, "w2": w, "type": "D", "desc": "Self weight"})
        self.all_dist = dls
        cases: dict = {}

        def vec(t, span):
            key = (t, span if t in pattern else None)
            if key not in cases:
                cases[key] = (np.zeros(2 * self.nn), np.zeros((self.ne, 4)))
            return cases[key]

        xa, xb = x[:-1] / 12, x[1:] / 12
        for d in dls:
            sel = np.where((xa >= d["x1"] - TOL) & (xb <= d["x2"] + TOL))[0]
            if len(sel) == 0:
                continue
            slope = (d["w2"] - d["w1"]) / (d["x2"] - d["x1"])
            w1 = (d["w1"] + slope * (xa[sel] - d["x1"])) / 12.0
            w2 = (d["w1"] + slope * (xb[sel] - d["x1"])) / 12.0
            l = le[sel]
            feq = np.stack([
                -(7 * w1 + 3 * w2) * l / 20,
                -(3 * w1 + 2 * w2) * l ** 2 / 60,
                -(3 * w1 + 7 * w2) * l / 20,
                (2 * w1 + 3 * w2) * l ** 2 / 60,
            ], axis=1)
            for j, e in enumerate(sel):
                F, FE = vec(d["type"], int(self.el_span[e]))
                FE[e] += feq[j]
                F[2 * e: 2 * e + 4] += feq[j]
        self.point_cases = []
        for p in m["point_loads"]:
            i = int(np.argmin(np.abs(x - p["x"] * 12)))
            sp = int(np.clip(np.searchsorted(self.bounds, p["x"] + TOL) - 1, 0, self.nspans - 1))
            F, _ = vec(p["type"], sp)
            F[2 * i] += -p["P"]
            F[2 * i + 1] += p["M"] * 12.0
        self.case_keys = list(cases.keys())
        if cases:
            self.F = np.stack([cases[k][0] for k in self.case_keys], axis=1)
            self.FE = np.stack([cases[k][1] for k in self.case_keys], axis=0)
        else:
            self.F = np.zeros((2 * self.nn, 0))
            self.FE = np.zeros((0, self.ne, 4))
        self.types_present = {k[0] for k in self.case_keys}

    def _solve_cases(self):
        nc = len(self.case_keys)
        U = np.zeros((2 * self.nn, nc))
        if nc:
            U[self.free] = _solve(self.K, self.F, self.free)
        self.U = U
        ue = np.stack([U[0:-2:2], U[1:-2:2], U[2::2], U[3::2]], axis=1)
        f = np.einsum("eij,ejc->eic", self.ke, ue) - np.transpose(self.FE, (1, 2, 0))
        self.Vi, self.Mi = f[:, 0, :].T, -f[:, 1, :].T
        self.Vj, self.Mj = -f[:, 2, :].T, f[:, 3, :].T
        self.defl = -U[0::2].T
        self.R = self.K @ U - self.F

    def _subsets(self):
        n = self.nspans
        if n <= 5:
            return [s for r in range(1, n + 1) for s in itertools.combinations(range(n), r)]
        subs = [tuple(range(n)), tuple(range(0, n, 2)), tuple(range(1, n, 2))]
        return subs + [(i,) for i in range(n)] + [(i, i + 1) for i in range(n - 1)]

    def expand(self, combos: list):
        """Expand combinations with span-by-span live load patterns."""
        pattern = set(self.m["settings"]["pattern"])
        keys = self.case_keys
        W, labels, seen = [], [], set()
        full = tuple(range(self.nspans))
        for c in combos:
            pat_types = [t for t in c["factors"] if t in pattern and t in self.types_present]
            loaded = sorted({k[1] for k in keys if k[0] in pat_types and k[1] is not None})
            subs = self._subsets() if (pat_types and len(loaded) > 1) else [full]
            for s in subs:
                sset = set(s)
                w = np.array([c["factors"].get(t, 0.0) if (sp is None or sp in sset) else 0.0
                              for (t, sp) in keys])
                key = tuple(np.round(w, 9))
                if key in seen or not np.any(w):
                    continue
                seen.add(key)
                W.append(w)
                pat = ""
                if pat_types and len(loaded) > 1 and sset != set(full):
                    on = [str(i + 1) for i in sorted(sset & set(loaded))]
                    pat = f"{'/'.join(pat_types)} on span{'s' if len(on) != 1 else ''} {', '.join(on)}"
                labels.append({"name": c["name"], "ref": c["ref"], "pattern": pat, "factors": c["factors"]})
        if not W:
            return np.zeros((0, len(keys))), []
        return np.array(W), labels


# --------------------------------------------------------------------------- #
# design checks
# --------------------------------------------------------------------------- #
def _brace_points(m, flange):
    b = m["bracing"][flange]
    if b["mode"] == "continuous":
        return None
    return _unique_sorted([s["x"] for s in m["supports"]] + list(b["points"]))


def _label(lbl):
    s = lbl["name"]
    if lbl.get("pattern"):
        s += f" ({lbl['pattern']})"
    return s


def _flexure(fe: _FE, W, labels):
    m, mem = fe.m, fe.mem
    axis = m["settings"]["axis"]
    L = m["length"]
    Mi, Mj = W @ fe.Mi, W @ fe.Mj
    xn = fe.x / 12.0
    Mnode = np.concatenate([Mi, Mj[:, -1:]], axis=1)
    Mabs_all = max(float(np.max(np.abs(Mi))), float(np.max(np.abs(Mj))), 1e-9)
    tol = 1e-6 * Mabs_all
    use_cb = m["settings"]["use_Cb"]
    nW = len(W)
    rows = np.arange(nW)
    segs, best = [], None
    # weak-axis bending and closed sections have no lateral-torsional buckling to track
    no_ltb = axis == "y" or mem.family in ("HSSR", "PIPE")
    for flange, sign in (("top", 1.0), ("bottom", -1.0)):
        pts = None if no_ltb else _brace_points(m, flange)
        if pts is None:
            bounds = [(0.0, L, True)]
        else:
            b = _unique_sorted([0.0, L] + pts)
            bounds = [(a, c, False) for a, c in zip(b, b[1:])]
        for a, c, continuous in bounds:
            i0 = int(np.argmin(np.abs(xn - a)))
            i1 = int(np.argmin(np.abs(xn - c)))
            if i1 <= i0:
                continue
            Ms = np.concatenate([Mi[:, i0:i1], Mj[:, i0:i1]], axis=1)
            xs = np.concatenate([xn[i0:i1], xn[i0 + 1:i1 + 1]])
            comp = np.max(sign * Ms, axis=1)
            active = comp > tol
            if not np.any(active):
                segs.append({"flange": flange, "x1": a, "x2": c, "Lb": 0.0 if continuous else c - a,
                             "dcr": 0.0, "note": "flange not in compression"})
                continue
            method = "F1-1"
            if continuous:
                Lb = 0.0
                demand = comp
                Cb = np.ones(nW)
                idx = np.argmax(sign * Ms, axis=1)
                method = "braced" if not no_ltb else "n/a"
            else:
                Lb = (c - a) * 12.0
                opp = _brace_points(m, "bottom" if flange == "top" else "top")
                if opp is None:
                    opp_inside = "continuous"
                elif any(a + TOL < p < c - TOL for p in opp):
                    opp_inside = "discrete"
                else:
                    opp_inside = "none"

                def braced(xp):
                    return any(abs(xp - p) < TOL for p in pts)

                free_tip = (a < TOL and not braced(a)) or (c > L - TOL and not braced(c))
                if opp_inside == "none":
                    absM = np.abs(Ms)
                    idx = np.argmax(absM, axis=1)
                    demand = absM[rows, idx]
                    if free_tip:
                        Cb, method = np.ones(nW), "1.0 (free cantilever end)"
                    elif not use_cb:
                        Cb, method = np.ones(nW), "1.0"
                    else:
                        q = [a + (c - a) * f for f in (0.25, 0.5, 0.75)]
                        MA, MB, MC = (np.abs(np.array([np.interp(qq, xn, row) for row in Mnode])) for qq in q)
                        den = 2.5 * demand + 3 * MA + 4 * MB + 3 * MC
                        Cb = np.where(den > 0, 12.5 * demand / np.where(den > 0, den, 1), 1.0)
                else:
                    idx = np.argmax(sign * Ms, axis=1)
                    demand = comp
                    Cb = np.ones(nW)
                    method = "1.0 (free cantilever end)" if free_tip else "1.0 (conservative)"
                    if opp_inside == "continuous" and use_cb and not free_tip:
                        # AISC 360 Commentary Eq. C-F1-5: other flange continuously braced
                        ea, eb = sign * Mnode[:, i0], sign * Mnode[:, i1]
                        mc = sign * np.array([np.interp((a + c) / 2, xn, row) for row in Mnode])
                        Mo = np.maximum(ea, eb)
                        M1 = np.minimum(ea, eb)
                        at_end = (Mo > 0) & (Mo >= comp * (1 - 1e-6))
                        Mo_s = np.where(at_end, Mo, 1.0)
                        star = Mo_s + np.where(M1 > 0, M1, 0.0)
                        cby = 3.0 - (2.0 / 3.0) * (M1 / Mo_s) + (8.0 / 3.0) * (-mc) / star
                        Cb = np.where(at_end, np.maximum(cby, 1.0), 1.0)
                        method = "C-F1-5"
            base, cap, uses_cb, *_ = mem.flexure_parts(axis, Lb, flange)
            Mn = np.minimum(Cb * base if uses_cb else np.full(nW, base), cap)
            phiMn = PHI_B * Mn
            dcr = np.where(active, demand / phiMn, 0.0)
            k = int(np.argmax(dcr))
            cap_k = mem.flexure(axis, Lb, float(Cb[k]), flange)
            rec = {
                "flange": flange, "x1": a, "x2": c, "Lb": Lb / 12.0, "continuous": continuous,
                "Cb": float(Cb[k]), "cb_method": method, "Mu": float(Ms[k, idx[k]]) / 12.0,
                "x": float(xs[idx[k]]), "phiMn": cap_k["phiMn"] / 12.0, "eq": cap_k["eq"],
                "limit_state": cap_k["limit_state"], "dcr": float(dcr[k]), "combo": _label(labels[k]),
                "ref": labels[k]["ref"], "combo_index": k,
            }
            segs.append(rec)
            rec["_match"] = sign * rec["Mu"] >= 0
            if (best is None or rec["dcr"] > best["dcr"] + 1e-9
                    or (abs(rec["dcr"] - best["dcr"]) <= 1e-9 and rec["_match"] and not best["_match"])):
                best = rec
    if best is None:
        cap0 = mem.flexure(axis, 0.0, 1.0, "top")
        best = {"flange": "top", "x1": 0.0, "x2": L, "Lb": 0.0, "Cb": 1.0, "Mu": 0.0, "x": 0.0,
                "phiMn": cap0["phiMn"] / 12, "eq": cap0["eq"], "limit_state": cap0["limit_state"],
                "dcr": 0.0, "combo": "", "ref": "", "combo_index": 0, "continuous": True,
                "cb_method": "braced", "_match": True}
    return {"governing": best, "segments": segs, "Mi": Mi, "Mj": Mj}


def _shear(fe: _FE, W, labels):
    Vi, Vj = W @ fe.Vi, W @ fe.Vj
    V = np.concatenate([Vi, Vj], axis=1)
    xs = np.concatenate([fe.x[:-1], fe.x[1:]]) / 12.0
    k, j = np.unravel_index(int(np.argmax(np.abs(V))), V.shape)
    cap = fe.mem.shear(fe.m["settings"]["axis"])
    Vu = float(V[k, j])
    return {"Vu": Vu, "x": float(xs[j]), "phiVn": cap["phiVn"], "phi": cap["phi"], "Cv": cap["Cv"],
            "Aw": cap["Aw"], "eq": cap["eq"], "dcr": abs(Vu) / cap["phiVn"],
            "combo": _label(labels[k]), "ref": labels[k]["ref"], "combo_index": int(k), "Vi": Vi, "Vj": Vj}


def _deflection(fe: _FE, combos, limit, kind):
    W, labels = fe.expand(combos)
    out = {"kind": kind, "limit": limit, "spans": [], "governing": None, "env_max": None, "env_min": None}
    if len(W) == 0:
        return out
    D = W @ fe.defl
    out["env_max"], out["env_min"] = D.max(axis=0), D.min(axis=0)
    xn = fe.x / 12.0
    for i in range(fe.nspans):
        a, b = fe.bounds[i], fe.bounds[i + 1]
        sel = np.where((xn >= a - TOL) & (xn <= b + TOL))[0]
        sub = D[:, sel]
        k, j = np.unravel_index(int(np.argmax(np.abs(sub))), sub.shape)
        d = float(sub[k, j])
        Ls = (b - a) * 12.0
        Leff = 2 * Ls if fe.span_cant[i] else Ls
        allow = Leff / limit if limit > 0 else float("inf")
        ratio = Leff / abs(d) if abs(d) > 1e-9 else float("inf")
        rec = {"span": i + 1, "x1": a, "x2": b, "cantilever": bool(fe.span_cant[i]), "defl": d,
               "x": float(xn[sel[j]]), "allow": allow, "ratio": ratio if math.isfinite(ratio) else None,
               "dcr": abs(d) / allow if math.isfinite(allow) else 0.0,
               "combo": _label(labels[k]), "ref": labels[k]["ref"]}
        out["spans"].append(rec)
        if out["governing"] is None or rec["dcr"] > out["governing"]["dcr"]:
            out["governing"] = rec
    return out


def _reactions(fe: _FE, Ws, Wa):
    m = fe.m
    out = []
    types = [t for t in LOAD_TYPES if t in fe.types_present]
    for s, node in zip(m["supports"], fe.sup_nodes):
        r = fe.R[2 * node]
        rm = fe.R[2 * node + 1] / 12.0 if s["type"] == "fixed" else None
        by_type = {t: float(sum(r[i] for i, k in enumerate(fe.case_keys) if k[0] == t)) for t in types}
        rec = {"x": s["x"], "type": s["type"], "by_type": by_type}
        for tag, W in (("lrfd", Ws), ("asd", Wa)):
            if len(W):
                v = W @ r
                rec[f"{tag}_max"], rec[f"{tag}_min"] = float(v.max()), float(v.min())
            else:
                rec[f"{tag}_max"] = rec[f"{tag}_min"] = 0.0
        if rm is not None:
            rec["M_by_type"] = {t: float(sum(rm[i] for i, k in enumerate(fe.case_keys) if k[0] == t)) for t in types}
            v = Ws @ rm if len(Ws) else np.zeros(1)
            rec["M_lrfd_max"], rec["M_lrfd_min"] = float(v.max()), float(v.min())
        out.append(rec)
    return out


def web_local_checks(mem: Member, Ru: float, lb: float, at_end: bool, label: str, x: float,
                     crip_end: bool | None = None):
    """AISC 360-22 J10.2 web local yielding and J10.3 web local crippling for a
    compressive concentrated force Ru (kip) on the flange of an I-shape or channel."""
    s, Fy = mem.s, mem.Fy
    tw, tf, d = s["tw"], s["tf"], s["d"]
    k = s.get("kdes") or s.get("k")
    # J10.2: at the member end when the force is within d of the end
    if at_end:
        Rn_y = Fy * tw * (2.5 * k + lb)                                     # J10-3
        eq_y = "J10-3"
    else:
        Rn_y = Fy * tw * (5 * k + lb)                                       # J10-2
        eq_y = "J10-2"
    # J10.3: end equations apply when the force is within d/2 of the end
    crip_end = at_end if crip_end is None else crip_end
    root = math.sqrt(E_STEEL * Fy * tf / tw)
    if not crip_end:
        Rn_c = 0.80 * tw ** 2 * (1 + 3 * (lb / d) * (tw / tf) ** 1.5) * root          # J10-4
        eq_c = "J10-4"
    elif lb / d <= 0.2:
        Rn_c = 0.40 * tw ** 2 * (1 + 3 * (lb / d) * (tw / tf) ** 1.5) * root          # J10-5a
        eq_c = "J10-5a"
    else:
        Rn_c = 0.40 * tw ** 2 * (1 + (4 * lb / d - 0.2) * (tw / tf) ** 1.5) * root    # J10-5b
        eq_c = "J10-5b"
    return [
        {"name": f"Web local yielding, {label}", "x": x, "Ru": Ru, "phiRn": 1.00 * Rn_y, "lb": lb,
         "dcr": Ru / Rn_y if Rn_y > 0 else 0.0, "eq": eq_y, "ref": "AISC 360-22 J10.2"},
        {"name": f"Web local crippling, {label}", "x": x, "Ru": Ru, "phiRn": 0.75 * Rn_c, "lb": lb,
         "dcr": Ru / (0.75 * Rn_c) if Rn_c > 0 else 0.0, "eq": eq_c, "ref": "AISC 360-22 J10.3"},
    ]


def _web_checks(fe: _FE, Ws, labels, reactions):
    m, mem = fe.m, fe.mem
    st = m["settings"]
    if not st["check_web"] or mem.family not in I_SHAPES + CHANNELS or st["axis"] != "x":
        return []
    d_ft = mem.s["d"] / 12.0
    L = m["length"]
    out = []
    for r in reactions:
        Ru = max(r["lrfd_max"], 0.0)
        if Ru <= 0:
            continue
        at_end = r["x"] < d_ft or r["x"] > L - d_ft
        crip = r["x"] < d_ft / 2 or r["x"] > L - d_ft / 2
        out += web_local_checks(mem, Ru, st["bearing_support"], at_end, f"support at {r['x']:g} ft", r["x"], crip)
    # point loads (downward) grouped by location
    locs = sorted({round(p["x"], 6) for p in m["point_loads"]})
    sup_x = [s["x"] for s in m["supports"]]
    for xp in locs:
        if any(abs(xp - sx) < 1e-6 for sx in sup_x):
            continue
        by_type = {}
        for p in m["point_loads"]:
            if abs(p["x"] - xp) < 1e-6:
                by_type[p["type"]] = by_type.get(p["type"], 0.0) + p["P"]
        best = 0.0
        for lbl in labels:
            v = sum(lbl["factors"].get(t, 0.0) * P for t, P in by_type.items())
            best = max(best, v)
        if best <= 0:
            continue
        at_end = xp < d_ft or xp > L - d_ft
        crip = xp < d_ft / 2 or xp > L - d_ft / 2
        out += web_local_checks(mem, best, st["bearing_point"], at_end, f"point load at {xp:g} ft", xp, crip)
    return out


def _r(a, n=4):
    return [round(float(v), n) for v in a]


def analyze(model: dict, diagrams: bool = True) -> dict:
    """Run the analysis and all checks. Returns a JSON-serializable dict."""
    m = normalize(model)
    try:
        fam = shapedb.get(m["shape"])["family"]
    except DesignError:
        raise
    if fam not in BEAM_FAMILIES:
        raise DesignError(f"{m['shape']}: angles are not supported as beams; use the member check module.")
    mem = Member(m["shape"], m["grade"], m["Fy"], orientation=m["settings"]["orientation"])
    m["shape"], m["grade"], m["Fy"] = mem.name, mem.grade, mem.Fy
    axis = m["settings"]["axis"]
    fe = _FE(m, mem)
    st = m["settings"]
    present = fe.types_present
    if not present:
        raise DesignError("No loads on the beam. Add a load or turn on self weight.")

    Ws, Ls = fe.expand(strength_combos(present, st))
    if len(Ws) == 0:
        raise DesignError("No strength load combination applies to the loads entered.")
    flex = _flexure(fe, Ws, Ls)
    shear = _shear(fe, Ws, Ls)
    d_tl = _deflection(fe, service_combos(present, st, True), st["defl_limit_TL"], "TL")
    d_ll = _deflection(fe, transient_combos(present, st), st["defl_limit_LL"], "LL")
    Wa, La = fe.expand(service_combos(present, st, False))
    reactions = _reactions(fe, Ws, Wa)
    web = _web_checks(fe, Ws, Ls, reactions)

    g = flex["governing"]
    checks = {
        "flexure": {"dcr": g["dcr"], "ok": g["dcr"] <= 1.0},
        "shear": {"dcr": shear["dcr"], "ok": shear["dcr"] <= 1.0},
        "defl_TL": {"dcr": d_tl["governing"]["dcr"] if d_tl["governing"] else 0.0},
        "defl_LL": {"dcr": d_ll["governing"]["dcr"] if d_ll["governing"] else 0.0},
    }
    for k in ("defl_TL", "defl_LL"):
        checks[k]["ok"] = checks[k]["dcr"] <= 1.0
    if web:
        wmax = max(web, key=lambda w: w["dcr"])
        checks["web"] = {"dcr": wmax["dcr"], "ok": wmax["dcr"] <= 1.0}
    ok = all(c["ok"] for c in checks.values())

    I = mem.Ix if axis == "x" else mem.Iy
    defl_dcr = max(checks["defl_TL"]["dcr"], checks["defl_LL"]["dcr"])
    pv = mem.shear(axis)
    fl_cls = mem.flexure_class()
    ltb = mem.ltb_params(axis)
    sec = {"name": mem.name, "family": mem.family, "grade": mem.grade, "Fy": mem.Fy, "Fu": mem.Fu,
           **mem.describe(), "phiVn": pv["phiVn"], "phi_v": pv["phi"], "Cv": pv["Cv"], "Aw": pv["Aw"],
           "phiMn_braced": mem.flexure(axis, 0.0, 1.0, "top")["phiMn"] / 12,
           "class": {k: (round(v, 3) if isinstance(v, float) else v) for k, v in fl_cls.items()},
           "I_used": I, "I_req_defl": I * defl_dcr}
    if ltb:
        sec["Lp"], sec["Lr"] = ltb["Lp"] / 12, ltb["Lr"] / 12
    res = {
        "ok": ok,
        "model": m,
        "codes": {"steel": "AISC 360-22 (LRFD)", "loads": "ASCE 7-22", "building": "2025 CBC / 2024 IBC"},
        "section": sec,
        "checks": checks,
        "flexure": {k: v for k, v in g.items() if k not in ("combo_index", "_match")},
        "flexure_segments": [{k: v for k, v in s.items() if k not in ("combo_index", "_match")}
                             for s in flex["segments"]],
        "shear": {k: v for k, v in shear.items() if k not in ("Vi", "Vj", "combo_index")},
        "web": web,
        "deflection": {
            "TL": {"limit": d_tl["limit"], "governing": d_tl["governing"], "spans": d_tl["spans"]},
            "LL": {"limit": d_ll["limit"], "governing": d_ll["governing"], "spans": d_ll["spans"]},
        },
        "reactions": reactions,
        "spans": [{"x1": a, "x2": b, "cantilever": bool(c)}
                  for a, b, c in zip(fe.bounds, fe.bounds[1:], fe.span_cant)],
        "n_strength_combos": int(len(Ws)),
        "loads_applied": fe.all_dist,
        "notes": _notes(m, mem, web),
    }
    if diagrams:
        x2 = np.empty(2 * fe.ne)
        x2[0::2], x2[1::2] = fe.x[:-1] / 12, fe.x[1:] / 12

        def weave(a, b):
            o = np.empty(2 * fe.ne)
            o[0::2], o[1::2] = a, b
            return o

        Mi, Mj, Vi, Vj = flex["Mi"] / 12, flex["Mj"] / 12, shear["Vi"], shear["Vj"]
        km, kv = g["combo_index"], shear["combo_index"]
        res["diagrams"] = {
            "x": _r(x2), "xn": _r(fe.x / 12),
            "M_max": _r(weave(Mi.max(0), Mj.max(0)), 3), "M_min": _r(weave(Mi.min(0), Mj.min(0)), 3),
            "M_gov": _r(weave(Mi[km], Mj[km]), 3),
            "V_max": _r(weave(Vi.max(0), Vj.max(0)), 3), "V_min": _r(weave(Vi.min(0), Vj.min(0)), 3),
            "V_gov": _r(weave(Vi[kv], Vj[kv]), 3),
            "TL_max": _r(d_tl["env_max"], 5) if d_tl["env_max"] is not None else [],
            "TL_min": _r(d_tl["env_min"], 5) if d_tl["env_min"] is not None else [],
            "LL_max": _r(d_ll["env_max"], 5) if d_ll["env_max"] is not None else [],
            "LL_min": _r(d_ll["env_min"], 5) if d_ll["env_min"] is not None else [],
        }
        res["diagrams"] = _decimate(res["diagrams"])
    return res


def _decimate(dg, target=700):
    """Thin out diagram arrays for transfer while keeping extremes."""
    n = len(dg["x"])
    if n <= target:
        return dg
    step = max(1, n // target)
    keep = set(range(0, n, step)) | {n - 1}
    for key in ("M_max", "M_min", "V_max", "V_min", "M_gov", "V_gov"):
        arr = dg[key]
        keep.add(int(np.argmax(arr)))
        keep.add(int(np.argmin(arr)))
    idx = sorted(keep)
    out = {k: [v[i] for i in idx] for k, v in dg.items() if k not in ("xn", "TL_max", "TL_min", "LL_max", "LL_min")}
    nn = len(dg["xn"])
    if nn > target:
        st = max(1, nn // target)
        keepn = set(range(0, nn, st)) | {nn - 1}
        for key in ("TL_max", "TL_min", "LL_max", "LL_min"):
            if dg[key]:
                keepn.add(int(np.argmax(dg[key])))
                keepn.add(int(np.argmin(dg[key])))
        ni = sorted(keepn)
        out["xn"] = [dg["xn"][i] for i in ni]
        for key in ("TL_max", "TL_min", "LL_max", "LL_min"):
            out[key] = [dg[key][i] for i in ni] if dg[key] else []
    else:
        for key in ("xn", "TL_max", "TL_min", "LL_max", "LL_min"):
            out[key] = dg[key]
    return out


def _notes(m, mem, web):
    notes = []
    st = m["settings"]
    if mem.family in ("HSS", "HSSR", "PIPE"):
        notes.append("Concentrated-force checks on HSS walls (Chapter K) are not included.")
    if st["axis"] == "y":
        notes.append("Weak-axis bending: lateral-torsional buckling does not apply (Section F6).")
    if web:
        notes.append(f"J10 web checks assume {st['bearing_support']:g} in. bearing at supports and "
                     f"{st['bearing_point']:g} in. under point loads, no stiffeners.")
    if mem.family in TEES:
        notes.append("Tee orientation: " + ("flange on top (stem down)." if st["orientation"] != "stem_up"
                                            else "stem up (flange on bottom)."))
    notes.append("Not checked: torsion, vibration, ponding, connections, bearing plates.")
    return notes


def design(model: dict, families=("W",), min_depth=None, max_depth=None, count=6) -> list:
    """Lightest shapes that pass every check for the model as loaded."""
    base = normalize(model)
    base["settings"]["mesh"] = min(base["settings"]["mesh"], 200)
    out = []
    cands = sorted(shapedb.all_shapes(families), key=lambda s: (s["W"], s.get("d") or s.get("Ht") or s.get("OD") or 0))
    for s in cands:
        nominal = shapedb.nominal_depth(s)
        if min_depth and nominal < float(min_depth):
            continue
        if max_depth and nominal > float(max_depth):
            continue
        trial = dict(base, shape=s["shape"], grade=None if base["grade"] in (None, "A992", "A500 Gr. C") else base["grade"])
        try:
            r = analyze(trial, diagrams=False)
        except DesignError:
            continue
        if r["ok"]:
            c = r["checks"]
            out.append({"shape": s["shape"], "W": s["W"], "d": s.get("d") or s.get("Ht") or s.get("OD"),
                        **{k: round(v["dcr"], 3) for k, v in c.items()}})
            if len(out) >= count:
                break
    return out
