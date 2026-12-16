"""Rigid diaphragm: distribution of a story shear to walls and frames.

Each resisting element is a spring with a strong-axis stiffness along its own length
(and optionally a weak-axis stiffness). The diaphragm is a rigid body with three degrees
of freedom (ux, uy, rotation). Element forces follow from direct shear plus inherent and
accidental torsion (ASCE 7-22 12.8.4.1, 12.8.4.2); the torsional irregularity ratio and
the amplification factor Ax (12.8.4.3) are reported for each direction.

Units: ft for plan coordinates, kip, kip/in for stiffness.
"""
from __future__ import annotations

import math

import numpy as np

from .common import DesignError, num, Steps


def _wall_k(e, label):
    """In-plane stiffness (kip/in) of a solid wall pier: flexure + shear."""
    H = num(e.get("H"), f"{label}: height", 0.5) * 12
    L = num(e.get("L"), f"{label}: length", 0.25) * 12
    t = num(e.get("t"), f"{label}: thickness", 0.5)
    E = num(e.get("E"), f"{label}: E", 10, default=1800)
    Ev = num(e.get("Ev"), f"{label}: Ev", 1, default=0.4 * E)
    I, A = t * L ** 3 / 12, t * L
    c = 12 if e.get("fixity", "cantilever") == "fixed" else 3
    return 1 / (H ** 3 / (c * E * I) + 1.2 * H / (Ev * A))


def _elements(model):
    out = []
    for i, e in enumerate(model.get("elements") or []):
        name = str(e.get("name") or f"E{i + 1}")
        kind = e.get("type", "length")
        x, y = num(e.get("x"), f"{name}: x"), num(e.get("y"), f"{name}: y")
        ang = math.radians(num(e.get("angle"), f"{name}: angle", -360, 360, default=0))
        L = None
        if kind == "wall":
            k = _wall_k(e, name)
            L = float(e["L"])
        elif kind == "k":
            k = num(e.get("k"), f"{name}: stiffness", 0)
            L = num(e.get("L"), f"{name}: length", 0, default=0) or None
        else:
            L = num(e.get("L"), f"{name}: length", 0.1)
            k = L
        kw = num(e.get("k_weak"), f"{name}: weak-axis stiffness", 0, default=0)
        out.append({"name": name, "type": kind, "x": x, "y": y, "angle": ang, "k": k, "kw": kw, "L": L})
    if len(out) < 2:
        raise DesignError("Enter at least two resisting elements.")
    return out


def analyze(model):
    els = _elements(model)
    relative = any(e["type"] == "length" for e in els)
    if relative and any(e["type"] != "length" for e in els):
        raise DesignError("Do not mix length-proportional elements with walls or stiffness elements: their rigidities are not on the same scale.")
    Lx = num(model.get("Lx"), "Plan dimension along X", 1)
    Ly = num(model.get("Ly"), "Plan dimension along Y", 1)
    x0 = num(model.get("x0"), "Plan origin x", default=0.0) if model.get("x0") not in (None, "") else 0.0
    y0 = num(model.get("y0"), "Plan origin y", default=0.0) if model.get("y0") not in (None, "") else 0.0
    xm = num(model.get("xm"), "Load point x", default=x0 + Lx / 2)
    ym = num(model.get("ym"), "Load point y", default=y0 + Ly / 2)
    Fx = num(model.get("Fx"), "Story force in X", default=0)
    Fy = num(model.get("Fy"), "Story force in Y", default=0)
    if Fx == 0 and Fy == 0:
        raise DesignError("Enter a story force in X or Y.")
    pct = num(model.get("ecc_pct"), "Accidental eccentricity", 0, 25, default=5) / 100
    ortho = model.get("orthogonal", "independent") == "100_30"
    ex, ey = pct * Lx, pct * Ly

    K = np.zeros((3, 3))
    for e in els:
        c, s = math.cos(e["angle"]), math.sin(e["angle"])
        e["Kxx"] = e["k"] * c * c + e["kw"] * s * s
        e["Kyy"] = e["k"] * s * s + e["kw"] * c * c
        e["Kxy"] = (e["k"] - e["kw"]) * s * c
        B = np.array([[1, 0, -e["y"]], [0, 1, e["x"]]])
        ke = np.array([[e["Kxx"], e["Kxy"]], [e["Kxy"], e["Kyy"]]])
        e["B"], e["ke"] = B, ke
        K += B.T @ ke @ B
    scale = max(abs(K[0, 0]), abs(K[1, 1]), 1e-12)
    if K[0, 0] < 1e-9 * scale and Fx or K[1, 1] < 1e-9 * scale and Fy:
        raise DesignError("No element resists load in one of the loaded directions.")
    try:
        if np.linalg.cond(K) > 1e12:
            raise np.linalg.LinAlgError
        Kinv = np.linalg.inv(K)
    except np.linalg.LinAlgError:
        raise DesignError("The element layout is unstable: it needs stiffness in two directions and torsional resistance "
                          "(at least three elements that are not all parallel or concurrent).")
    # centre of rigidity: translation without rotation
    A2 = np.array([[K[0, 1], -K[0, 0]], [K[1, 1], -K[0, 1]]])
    xr, yr = np.linalg.solve(A2, np.array([K[0, 2], K[1, 2]]))
    Jp = float(sum(e["Kyy"] * (e["x"] - xr) ** 2 + e["Kxx"] * (e["y"] - yr) ** 2 - 2 * e["Kxy"] * (e["x"] - xr) * (e["y"] - yr) for e in els))

    def solve(px, py, xp, yp):
        return Kinv @ np.array([px, py, xp * py - yp * px])

    def forces(u):
        out = []
        for e in els:
            f = e["ke"] @ (e["B"] @ u)
            c, s = math.cos(e["angle"]), math.sin(e["angle"])
            out.append(float(f[0] * c + f[1] * s))
        return out

    cases = []

    def add(name, px, py, dx, dy, group):
        u = solve(px, py, xm + dx, ym + dy)
        ud = solve(px, py, xr, yr)
        cases.append({"name": name, "Px": px, "Py": py, "x": xm + dx, "y": ym + dy, "group": group,
                      "T": (xm + dx - xr) * py - (ym + dy - yr) * px,
                      "u": u, "V": forces(u), "Vd": forces(ud)})

    if ortho:
        for a, b, tag in ((1.0, 0.3, "X"), (0.3, 1.0, "Y")):
            for sx in (1, -1):
                for sy in (1, -1):
                    px, py = sx * a * Fx, sy * b * Fy
                    if px == 0 and py == 0:
                        continue
                    for sg in ((1, -1) if pct else (0,)):
                        dx, dy = (0, sg * ey) if tag == "X" else (sg * ex, 0)
                        nm = f"{'+' if sx > 0 else '−'}{a:g}X {'+' if sy > 0 else '−'}{b:g}Y, e {'+' if sg > 0 else '−' if sg < 0 else '0'}"
                        add(nm, px, py, dx, dy, tag)
    else:
        if Fx:
            add("X, no accidental", Fx, 0, 0, 0, "X")
            if pct:
                add("X, +ey", Fx, 0, 0, ey, "X")
                add("X, −ey", Fx, 0, 0, -ey, "X")
        if Fy:
            add("Y, no accidental", 0, Fy, 0, 0, "Y")
            if pct:
                add("Y, +ex", 0, Fy, ex, 0, "Y")
                add("Y, −ex", 0, Fy, -ex, 0, "Y")

    rows = []
    for i, e in enumerate(els):
        j = max(range(len(cases)), key=lambda c: abs(cases[c]["V"][i]))
        V, Vd = cases[j]["V"][i], cases[j]["Vd"][i]
        rows.append({"name": e["name"], "type": e["type"], "x": e["x"], "y": e["y"], "angle": math.degrees(e["angle"]),
                     "k": e["k"], "L": e["L"], "V": abs(V), "V_direct": Vd * (1 if V >= 0 else -1),
                     "V_torsion": (V - Vd) * (1 if V >= 0 else -1), "case": cases[j]["name"],
                     "v_plf": abs(V) * 1000 / e["L"] if e["L"] else None,
                     "by_case": [round(c["V"][i], 3) for c in cases]})

    # torsional irregularity: edge displacements in the loaded direction with accidental torsion
    irr = []
    if not ortho:
        for d, F in (("X", Fx), ("Y", Fy)):
            if not F:
                continue
            worst = None
            for c in cases:
                if c["group"] != d or "no accidental" in c["name"] and pct:
                    continue
                ux, uy, th = c["u"]
                if d == "X":
                    a, b = ux - th * y0, ux - th * (y0 + Ly)
                else:
                    a, b = uy + th * x0, uy + th * (x0 + Lx)
                dmax, davg = max(abs(a), abs(b)), abs(a + b) / 2
                ratio = dmax / davg if davg > 1e-12 else 99.0
                if worst is None or ratio > worst["ratio"]:
                    worst = {"dir": d, "case": c["name"], "d_max": dmax, "d_avg": davg, "ratio": ratio}
            worst["Ax"] = min(3.0, max(1.0, (worst["ratio"] / 1.2) ** 2))
            worst["class"] = "extreme (1b)" if worst["ratio"] > 1.4 else "torsional (1a)" if worst["ratio"] > 1.2 else "none"
            irr.append(worst)

    st = Steps()
    st.head("Stiffness")
    st.add("ΣKxx", K[0, 0], "" if relative else "k/in", "sum of element stiffness along X")
    st.add("ΣKyy", K[1, 1], "" if relative else "k/in", "sum of element stiffness along Y")
    st.add("Centre of rigidity x", xr, "ft", "Σ(x·Kyy) / ΣKyy for an orthogonal layout")
    st.add("Centre of rigidity y", yr, "ft", "Σ(y·Kxx) / ΣKxx for an orthogonal layout")
    st.add("Polar stiffness Jp", Jp, "", "Σ(Kyy·dx² + Kxx·dy² − 2·Kxy·dx·dy) about the centre of rigidity")
    st.head("Eccentricity")
    st.add("Inherent ex", xm - xr, "ft", "load point x − centre of rigidity x")
    st.add("Inherent ey", ym - yr, "ft", "load point y − centre of rigidity y")
    st.add("Accidental ex", ex, "ft", f"{pct * 100:g}% × {Lx:g} ft", "ASCE 7 12.8.4.2")
    st.add("Accidental ey", ey, "ft", f"{pct * 100:g}% × {Ly:g} ft", "ASCE 7 12.8.4.2")

    notes = ["Rigid diaphragm: element shear = direct shear in proportion to stiffness + torsional shear in proportion to stiffness × distance from the centre of rigidity.",
             "The largest shear from all cases is reported for each element; accidental torsion never reduces a shear because the case without it is included."]
    if relative:
        notes.append("Stiffness is taken proportional to wall length, so forces are valid but displacements are relative only.")
    if ortho:
        notes.append("100% + 30% orthogonal combinations (ASCE 7 12.5.3.1) with accidental eccentricity applied to the primary direction. Torsional irregularity is evaluated in the independent-direction mode.")
    for w in irr:
        if w["ratio"] > 1.2:
            notes.append(f"{w['dir']} direction: δmax/δavg = {w['ratio']:.2f} exceeds 1.2, a torsional irregularity (ASCE 7 Table 12.3-1). "
                         f"Where 12.8.4.3 applies, amplify the accidental torsion by Ax = {w['Ax']:.2f}.")

    return {
        "ok": True, "relative": relative, "cr": [float(xr), float(yr)], "load_point": [xm, ym], "Jp": Jp,
        "Kxx": float(K[0, 0]), "Kyy": float(K[1, 1]), "e_inherent": [xm - float(xr), ym - float(yr)], "e_accidental": [ex, ey],
        "plan": {"x0": x0, "y0": y0, "Lx": Lx, "Ly": Ly}, "Fx": Fx, "Fy": Fy,
        "elements": rows,
        "cases": [{"name": c["name"], "Px": c["Px"], "Py": c["Py"], "x": c["x"], "y": c["y"], "T": float(c["T"]),
                   "ux": float(c["u"][0] - c["u"][2] * yr), "uy": float(c["u"][1] + c["u"][2] * xr), "rot": float(c["u"][2] / 12)} for c in cases],
        "irregularity": irr, "steps": st.list(), "notes": notes,
    }
