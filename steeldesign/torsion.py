"""Torsion of open I-shaped steel beams with warping (AISC Design Guide 9, AISC 360-22 H3.3).

The torsion equation E Cw θ'''' − G J θ'' = t is solved by finite elements (cubic Hermite
elements in θ and θ'), so any mix of concentrated and distributed torques and pinned, fixed
or free torsional ends is handled. Flexure is that of a simply supported span.

Units: kip, inch, ksi, radians. Loads entered are factored (LRFD).
"""
from __future__ import annotations

import math

import numpy as np

from . import shapes
from .common import DesignError, num, check, Steps, E, G

NE = 400


def solve_theta(L, ECw, GJ, ends, torques, dist):
    """θ, θ', θ'', θ''' along the member.

    ends: ('pinned'|'fixed'|'free', ...) at z = 0 and L. torques: [(z, T)], dist: [(z1, z2, t)].
    Returns z, th, th1, th2 (node average), th3 (element values, each side of a node).
    """
    nn = NE + 1
    le = L / NE
    z = np.linspace(0, L, nn)
    kb = ECw / le ** 3 * np.array([[12, 6 * le, -12, 6 * le], [6 * le, 4 * le ** 2, -6 * le, 2 * le ** 2],
                                    [-12, -6 * le, 12, -6 * le], [6 * le, 2 * le ** 2, -6 * le, 4 * le ** 2]])
    kg = GJ / (30 * le) * np.array([[36, 3 * le, -36, 3 * le], [3 * le, 4 * le ** 2, -3 * le, -le ** 2],
                                     [-36, -3 * le, 36, -3 * le], [3 * le, -le ** 2, -3 * le, 4 * le ** 2]])
    ke = kb + kg
    K = np.zeros((2 * nn, 2 * nn))
    for e in range(NE):
        K[2 * e:2 * e + 4, 2 * e:2 * e + 4] += ke
    F = np.zeros(2 * nn)
    for zt, T in torques:
        F[2 * int(round(zt / le))] += T
    for z1, z2, t in dist:
        for e in range(NE):
            a, b = max(z[e], z1), min(z[e + 1], z2)
            if b - a > 1e-9:
                frac = (b - a) / le
                F[2 * e] += t * le * frac / 2
                F[2 * e + 2] += t * le * frac / 2
                if frac > 0.999:
                    F[2 * e + 1] += t * le ** 2 / 12
                    F[2 * e + 3] -= t * le ** 2 / 12
    fixed = []
    for node, kind in ((0, ends[0]), (nn - 1, ends[1])):
        if kind in ("pinned", "fixed"):
            fixed.append(2 * node)
        if kind == "fixed":
            fixed.append(2 * node + 1)
    if not any(d % 2 == 0 for d in fixed):
        raise DesignError("The beam needs torsional restraint at one end or more.")
    free = [d for d in range(2 * nn) if d not in fixed]
    u = np.zeros(2 * nn)
    u[free] = np.linalg.solve(K[np.ix_(free, free)], F[free])
    th, th1 = u[0::2], u[1::2]
    # curvature at element ends and third derivative per element from the shape functions
    th2_i = (-6 * th[:-1] - 4 * le * th1[:-1] + 6 * th[1:] - 2 * le * th1[1:]) / le ** 2
    th2_j = (6 * th[:-1] + 2 * le * th1[:-1] - 6 * th[1:] + 4 * le * th1[1:]) / le ** 2
    th3 = (12 * th[:-1] + 6 * le * th1[:-1] - 12 * th[1:] + 6 * le * th1[1:]) / le ** 3
    th2 = np.zeros(nn)
    th2[0], th2[-1] = th2_i[0], th2_j[-1]
    th2[1:-1] = (th2_j[:-1] + th2_i[1:]) / 2
    for node, kind in ((0, ends[0]), (nn - 1, ends[1])):
        if kind in ("pinned", "free"):
            th2[node] = 0.0
    th3n = np.zeros(nn)
    th3n[0], th3n[-1] = th3[0], th3[-1]
    th3n[1:-1] = np.where(np.abs(th3[:-1]) > np.abs(th3[1:]), th3[:-1], th3[1:])
    return z, th, th1, th2, th3n


def analyze(model: dict) -> dict:
    s = shapes.get(str(model.get("shape") or "W12x58"))
    if s["family"] not in ("W", "S", "M", "HP") or not s.get("Wno"):
        raise DesignError("Torsion with warping is available for W, S, M and HP shapes.")
    Fy = num(model.get("Fy"), "Fy", 30, 80, default=50)
    L = num(model.get("length"), "Span", 1, 200) * 12
    ends = (model.get("end_left", "pinned"), model.get("end_right", "pinned"))
    for e in ends:
        if e not in ("pinned", "fixed", "free"):
            raise DesignError("Torsional end condition must be pinned, fixed or free.")
    lf = num(model.get("load_factor"), "Average load factor", 1, 2, default=1.5)
    rot_lim = num(model.get("rotation_limit"), "Rotation limit", 0.1, 20, default=1.0)
    torques, dist, pts, udl = [], [], [], []
    for i, p in enumerate(model.get("point_loads") or []):
        x = num(p.get("x"), f"Point load {i + 1} location", 0, L / 12) * 12
        P = num(p.get("P") or 0, f"Point load {i + 1} P")
        e = num(p.get("e") or 0, f"Point load {i + 1} eccentricity")
        T = num(p.get("T") or 0, f"Point load {i + 1} torque") * 12
        pts.append((x, P))
        if P * e + T:
            torques.append((x, P * e + T))
    for i, d in enumerate(model.get("dist_loads") or []):
        w = num(d.get("w") or 0, f"Distributed load {i + 1} w") / 12
        e = num(d.get("e") or 0, f"Distributed load {i + 1} eccentricity")
        x1 = num(d.get("x1") if d.get("x1") not in ("", None) else 0, f"Distributed load {i + 1} start", 0, L / 12) * 12
        x2 = num(d.get("x2") if d.get("x2") not in ("", None) else L / 12, f"Distributed load {i + 1} end", 0, L / 12) * 12
        if x2 <= x1:
            raise DesignError(f"Distributed load {i + 1}: end must be past start.")
        udl.append((x1, x2, w))
        if w * e:
            dist.append((x1, x2, w * e))
    if not torques and not dist:
        raise DesignError("No torsion: give a load an eccentricity or enter a torque.")
    J, Cw, Wno, Sw1, Qf, Qw = (float(s[k]) for k in ("J", "Cw", "Wno", "Sw1", "Qf", "Qw"))
    a = math.sqrt(E * Cw / (G * J))
    z, th, th1, th2, th3 = solve_theta(L, E * Cw, G * J, ends, torques, dist)
    # simple-span flexure
    R1 = sum(P * (L - x) / L for x, P in pts) + sum(w * (x2 - x1) * (L - (x1 + x2) / 2) / L for x1, x2, w in udl)
    V = np.full(len(z), R1)
    M = R1 * z
    for x, P in pts:
        V -= np.where(z > x + 1e-9, P, 0.0)
        M -= np.where(z > x, P * (z - x), 0.0)
    for x1, x2, w in udl:
        c = np.clip(z, x1, x2) - x1
        V -= w * c
        M -= w * c * (z - x1 - c / 2)
    tf, tw, Sx, Ix = float(s["tf"]), float(s["tw"]), float(s["Sx"]), float(s["Ix"])
    sig_b = np.abs(M) / Sx
    sig_w = E * Wno * np.abs(th2)
    tau_t_f, tau_t_w = G * tf * np.abs(th1), G * tw * np.abs(th1)
    tau_w = E * Sw1 * np.abs(th3) / tf
    tau_b_w = np.abs(V) * Qw / (Ix * tw)
    tau_b_f = np.abs(V) * Qf / (Ix * tf)
    sig = sig_b + sig_w
    tau_f = tau_t_f + tau_w + tau_b_f
    tau_web = tau_t_w + tau_b_w
    i_s, i_f, i_wb, i_r = int(np.argmax(sig)), int(np.argmax(tau_f)), int(np.argmax(tau_web)), int(np.argmax(np.abs(th)))
    rot = float(abs(th[i_r])) / lf
    checks = [
        check("Normal stress, flange tip", sig[i_s], 0.9 * Fy, "AISC 360-22 H3.3(a); DG9 4.7", "ksi", f"bending {sig_b[i_s]:.1f} + warping {sig_w[i_s]:.1f} ksi at x = {z[i_s] / 12:.2f} ft"),
        check("Shear stress, flange", tau_f[i_f], 0.9 * 0.6 * Fy, "AISC 360-22 H3.3(b); DG9 4.7", "ksi",
              f"pure torsion {tau_t_f[i_f]:.1f} + warping {tau_w[i_f]:.1f} + bending {tau_b_f[i_f]:.1f} ksi at x = {z[i_f] / 12:.2f} ft"),
        check("Shear stress, web", tau_web[i_wb], 0.9 * 0.6 * Fy, "AISC 360-22 H3.3(b); DG9 4.7", "ksi",
              f"pure torsion {tau_t_w[i_wb]:.1f} + bending {tau_b_w[i_wb]:.1f} ksi at x = {z[i_wb] / 12:.2f} ft"),
        check("Service rotation", math.degrees(rot), rot_lim, "serviceability, user limit", "°", f"factored rotation / {lf:g} at x = {z[i_r] / 12:.2f} ft"),
    ]
    st = Steps()
    st.head("Torsional properties")
    st.add("J", J, "in⁴"); st.add("Cw", Cw, "in⁶"); st.add("Wno", Wno, "in²"); st.add("Sw1", Sw1, "in⁴")
    st.add("a", a, "in", "√(E Cw / G J)", "DG9 Eq. 3.6")
    st.add("L / a", L / a, "", "small values: warping governs; large values: pure torsion governs")
    st.head("Stresses")
    st.add("Warping normal stress", float(sig_w.max()), "ksi", "E Wno θ''", "DG9 Eq. 4.3a")
    st.add("Pure torsion shear, flange", float(tau_t_f.max()), "ksi", "G tf θ'", "DG9 Eq. 4.1")
    st.add("Warping shear, flange", float(tau_w.max()), "ksi", "E Sw1 θ''' / tf", "DG9 Eq. 4.2a")
    st.add("Maximum rotation (factored)", math.degrees(float(np.abs(th).max())), "°", "")
    step = 4
    gov = max(checks, key=lambda c: c["dcr"])
    return {"ok": all(c["ok"] for c in checks), "dcr": gov["dcr"], "governing": gov["name"], "checks": checks, "shape": s["shape"], "a": a, "L_over_a": L / a,
            "rotation_deg": math.degrees(rot), "rotation_factored_deg": math.degrees(float(np.abs(th).max())),
            "T_total": float(sum(T for _, T in torques) + sum(t * (b - a_) for a_, b, t in dist)) / 12,
            "M_max": float(np.abs(M).max()) / 12, "V_max": float(np.abs(V).max()),
            "sigma": {"bending": float(sig_b[i_s]), "warping": float(sig_w[i_s]), "total": float(sig[i_s])},
            "diagrams": {"x": [round(float(v) / 12, 3) for v in z[::step]], "theta": [round(math.degrees(float(v)), 4) for v in th[::step]],
                         "sig_w": [round(float(v), 3) for v in sig_w[::step]], "sig_b": [round(float(v), 3) for v in sig_b[::step]], "sig": [round(float(v), 3) for v in sig[::step]],
                         "tau_f": [round(float(v), 3) for v in tau_f[::step]], "tau_web": [round(float(v), 3) for v in tau_web[::step]]},
            "steps": st.list(),
            "notes": ["Elastic analysis of non-uniform torsion per AISC Design Guide 9, solved numerically for the loads and end conditions entered. Loads are factored (LRFD); flexure is that of a simply supported span.",
                      "Torsionally pinned: twist prevented, flanges free to warp (a typical shear connection). Fixed: twist and warping prevented. Free: unrestrained (cantilever tip).",
                      "Limit states are yielding under normal stress (φ = 0.90, Fn = Fy) and shear yielding (φ = 0.90, Fn = 0.6 Fy) per H3.3. Buckling limit states are NOT included: check lateral-torsional buckling and local buckling of the beam separately, and consider the reduced bending strength of a twisted beam (DG9 4.7.2 suggests amplifying the weak-axis and warping stresses).",
                      "Peak warping and bending normal stresses are added at the flange tip; warping shear is at mid-width of the flange, combined conservatively with the pure torsion shear.",
                      f"Service rotation is the factored rotation divided by the average load factor {lf:g}."]}
