"""Foundation tools: pile group reactions under a rigid cap, point load on a slab on grade
(Westergaard), and a beam on an elastic (Winkler) foundation."""
from __future__ import annotations

import math

import numpy as np

from .common import DesignError, num, check, Steps


# ---------------------------------------------------------------- pile group
def pile_group(model):
    piles = []
    if model.get("layout", "grid") == "grid":
        nx = int(num(model.get("nx"), "Piles along X", 1, 30, default=3))
        ny = int(num(model.get("ny"), "Piles along Y", 1, 30, default=2))
        sx = num(model.get("sx"), "Spacing along X", 0.1, default=3)
        sy = num(model.get("sy"), "Spacing along Y", 0.1, default=3)
        for j in range(ny):
            for i in range(nx):
                piles.append((f"{len(piles) + 1}", (i - (nx - 1) / 2) * sx, (j - (ny - 1) / 2) * sy))
    else:
        for i, p in enumerate(model.get("piles") or []):
            piles.append((str(p.get("name") or i + 1), num(p.get("x"), f"Pile {i + 1} x"), num(p.get("y"), f"Pile {i + 1} y")))
    n = len(piles)
    if n < 1:
        raise DesignError("Enter at least one pile.")
    xs, ys = np.array([p[1] for p in piles]), np.array([p[2] for p in piles])
    xc, yc = xs.mean(), ys.mean()
    dx, dy = xs - xc, ys - yc
    Ix, Iy, Ixy = float((dy ** 2).sum()), float((dx ** 2).sum()), float((dx * dy).sum())
    det = Ix * Iy - Ixy ** 2
    Wcap = num(model.get("cap_weight"), "Cap weight", 0, default=0)
    Qc = num(model.get("Q_comp"), "Allowable compression per pile", 0, default=60)
    Qt = num(model.get("Q_tens"), "Allowable tension per pile", 0, default=20)
    Ql = num(model.get("Q_lat"), "Allowable lateral per pile", 0, default=5)
    cases = model.get("cases") or [{"name": "D + L", "P": 300, "Mx": 0, "My": 120, "Vx": 10, "Vy": 0}]
    ex0, ey0 = num(model.get("x_load"), "Load point x", default=xc), num(model.get("y_load"), "Load point y", default=yc)
    rows, worst = [], {"c": (-1e99, None, None), "t": (1e99, None, None), "v": (0.0, None)}
    R_all = []
    for k, c in enumerate(cases):
        nm = str(c.get("name") or f"Case {k + 1}")
        P = num(c.get("P") or 0, f"{nm}: P") + Wcap * (1.0 if c.get("cap", True) else 0.0)
        # Mx: moment about X that compresses piles at +y; My: about Y that compresses piles at +x
        Mx = num(c.get("Mx") or 0, f"{nm}: Mx") + num(c.get("P") or 0, "P") * (ey0 - yc)
        My = num(c.get("My") or 0, f"{nm}: My") + num(c.get("P") or 0, "P") * (ex0 - xc)
        Vx, Vy = num(c.get("Vx") or 0, f"{nm}: Vx"), num(c.get("Vy") or 0, f"{nm}: Vy")
        if n == 1:
            if abs(Mx) > 1e-9 or abs(My) > 1e-9:
                raise DesignError("A single pile cannot resist moment by axial load.")
            R = np.array([P])
        elif det < 1e-9 * max(Ix, Iy, 1e-9) ** 2:
            # piles in one line: only the moment along the line can be resisted
            if min(Ix, Iy) > 1e-9 * max(Ix, Iy):
                raise DesignError("The piles are in one inclined row: enter the layout with the row along X or Y.")
            if Iy > Ix:
                if abs(Mx) > 1e-9:
                    raise DesignError(f"{nm}: the piles are in one row along X and cannot resist Mx.")
                R = P / n + My * dx / Iy
            else:
                if abs(My) > 1e-9:
                    raise DesignError(f"{nm}: the piles are in one row along Y and cannot resist My.")
                R = P / n + Mx * dy / Ix
        else:
            R = P / n + ((My * Ix - Mx * Ixy) * dx + (Mx * Iy - My * Ixy) * dy) / det
        V = math.hypot(Vx, Vy) / n
        R_all.append(R)
        i_max, i_min = int(np.argmax(R)), int(np.argmin(R))
        rows.append({"name": nm, "P": P, "Mx": Mx, "My": My, "R_max": float(R[i_max]), "pile_max": piles[i_max][0],
                     "R_min": float(R[i_min]), "pile_min": piles[i_min][0], "V_pile": V})
        if R[i_max] > worst["c"][0]:
            worst["c"] = (float(R[i_max]), nm, piles[i_max][0])
        if R[i_min] < worst["t"][0]:
            worst["t"] = (float(R[i_min]), nm, piles[i_min][0])
        if V > worst["v"][0]:
            worst["v"] = (V, nm)
    R_all = np.array(R_all)
    checks = [check("Pile compression", max(0.0, worst["c"][0]), Qc, "rigid cap, elastic pile group", "kip", f"{worst['c'][1]}, pile {worst['c'][2]}")]
    if worst["t"][0] < 0:
        checks.append(check("Pile tension", -worst["t"][0], Qt, "rigid cap, elastic pile group", "kip", f"{worst['t'][1]}, pile {worst['t'][2]}"))
    if worst["v"][0] > 0:
        checks.append(check("Lateral load per pile", worst["v"][0], Ql, "shear shared equally", "kip", worst["v"][1]))
    st = Steps()
    st.head("Pile group")
    st.add("Number of piles", n, "")
    st.add("Centroid", xc, "ft", f"x̄ = {xc:.3f}, ȳ = {yc:.3f}")
    st.add("Σy²", Ix, "ft²", "about the X axis through the centroid")
    st.add("Σx²", Iy, "ft²", "about the Y axis through the centroid")
    if abs(Ixy) > 1e-9:
        st.add("Σxy", Ixy, "ft²", "unsymmetrical layout: general bending formula used")
    st.add("Pile reaction", worst["c"][0], "kip", "R = P/n + My·x/Σx² + Mx·y/Σy²")
    gov = max(checks, key=lambda c: c["dcr"])
    return {"ok": all(c["ok"] for c in checks), "dcr": gov["dcr"], "governing": gov["name"], "checks": checks, "n": n, "centroid": [float(xc), float(yc)],
            "Ix": Ix, "Iy": Iy, "Ixy": Ixy, "cases": rows,
            "piles": [{"name": p[0], "x": p[1], "y": p[2], "R_max": float(R_all[:, i].max()), "R_min": float(R_all[:, i].min())} for i, p in enumerate(piles)],
            "steps": st.list(),
            "notes": ["Rigid cap on identical vertical piles with pinned heads: axial reactions vary linearly across the group. Loads are at the level the allowable capacities apply to (ASD or LRFD, used consistently).",
                      "Mx compresses the piles at +y and My compresses the piles at +x. Shear is shared equally; group effects, pile bending, battered piles and cap design are not checked.",
                      "Cap weight is added to the axial load of every case."]}


# ---------------------------------------------------------------- slab on grade
def slab_point_load(model):
    P = num(model.get("P"), "Load P", 0.001) * 1000          # lb
    hs = num(model.get("h"), "Slab thickness", 2, 48, default=6)
    fc = num(model.get("fc"), "f'c", 2000, 10000, default=4000)
    k = num(model.get("k"), "Subgrade modulus k", 10, 1000, default=150)     # pci
    mu = num(model.get("mu"), "Poisson's ratio", 0, 0.3, default=0.15)
    FS = num(model.get("FS"), "Safety factor", 1, 5, default=2.0)
    kind = model.get("contact", "plate")
    if kind == "tire":
        pres = num(model.get("tire_pressure"), "Tire pressure", 10, 400, default=100)
        A = P / pres
    else:
        bx, by = num(model.get("bx"), "Contact width", 0.5, default=6), num(model.get("by"), "Contact length", 0.5, default=6)
        A = bx * by
    a = math.sqrt(A / math.pi)
    Ec = 57000 * math.sqrt(fc)
    fr_coeff = num(model.get("mor_coeff"), "Modulus of rupture coefficient", 5, 12, default=9.0)
    MR = fr_coeff * math.sqrt(fc)
    l = (Ec * hs ** 3 / (12 * (1 - mu ** 2) * k)) ** 0.25
    b = math.sqrt(1.6 * a * a + hs * hs) - 0.675 * hs if a < 1.724 * hs else a
    st = Steps()
    st.head("Slab and load")
    st.add("Ec", Ec / 1000, "ksi", "57,000 √f'c")
    st.add("Modulus of rupture", MR, "psi", f"{fr_coeff:g} √f'c")
    st.add("Contact radius a", a, "in", f"√({A:.1f} in² / π)")
    st.add("Radius of relative stiffness l", l, "in", "[Ec h³ / (12 (1 − μ²) k)]^¼", "Westergaard")
    st.add("Equivalent radius b", b, "in", "√(1.6a² + h²) − 0.675h for a < 1.724h")
    s_int = 3 * P * (1 + mu) / (2 * math.pi * hs ** 2) * (math.log(l / b) + 0.6159)
    s_edge = 3 * (1 + mu) * P / (math.pi * (3 + mu) * hs ** 2) * (math.log(Ec * hs ** 3 / (100 * k * a ** 4)) + 1.84 - 4 * mu / 3 + (1 - mu) / 2 + 1.18 * (1 + 2 * mu) * a / l)
    s_cor = 3 * P / hs ** 2 * (1 - (a * math.sqrt(2) / l) ** 0.6)
    st.head("Flexural stress")
    st.add("Interior", s_int, "psi", "3P(1+μ)/(2πh²) [ln(l/b) + 0.6159]", "Westergaard")
    st.add("Edge", s_edge, "psi", "3(1+μ)P/(π(3+μ)h²) [ln(Ec h³/(100 k a⁴)) + 1.84 − 4μ/3 + (1−μ)/2 + 1.18(1+2μ)a/l]", "Westergaard 1948, circular area")
    st.add("Corner", s_cor, "psi", "3P/h² [1 − (a√2/l)^0.6]", "Westergaard")
    allow = MR / FS
    lt = num(model.get("load_transfer"), "Joint load transfer", 0, 0.5, default=0)
    pos = model.get("position", "all")
    checks = []
    if pos in ("all", "interior"):
        checks.append(check("Flexure, interior load", s_int, allow, "Westergaard; ACI 360R", "psi", "tension at the bottom"))
    if pos in ("all", "edge"):
        checks.append(check("Flexure, edge load", s_edge * (1 - lt), allow, "Westergaard; ACI 360R", "psi", f"free edge or joint with {lt * 100:g}% load transfer"))
    if pos in ("all", "corner"):
        checks.append(check("Flexure, corner load", s_cor * (1 - lt), allow, "Westergaard; ACI 360R", "psi", "tension at the top"))
    # punching (plain concrete, service load with the same safety factor) and bearing
    d = hs
    side = math.sqrt(A)
    bo = 4 * (side + d)
    vpun = P / (bo * d)
    checks.append(check("Punching shear", vpun, 0.27 * MR, "ACI 360R (allowable 0.27 MR)", "psi", f"perimeter at h/2 from a {side:.1f} in square"))
    checks.append(check("Bearing on concrete", P / A, 0.6 * fc * 0.7, "allowable 4.2 f'c / 10, interior load", "psi", ""))
    defl = P / (8 * k * l * l) * (1 + (1 / (2 * math.pi)) * (math.log(a / (2 * l)) + 0.5772 - 1.25) * (a / l) ** 2)
    gov = max(checks, key=lambda c: c["dcr"])
    return {"ok": all(c["ok"] for c in checks), "dcr": gov["dcr"], "governing": gov["name"], "checks": checks, "l": l, "a": a, "b": b, "Ec": Ec / 1000,
            "MR": MR, "allow": allow, "stress": {"interior": s_int, "edge": s_edge, "corner": s_cor}, "deflection_interior": defl, "steps": st.list(),
            "notes": ["Unreinforced slab on a Winkler subgrade, single load far from other loads. For wheel pairs or rack posts closer than about 3l apart, stresses from adjacent loads add and this check is not enough.",
                      f"Allowable flexural stress = modulus of rupture / safety factor = {MR:.0f} / {FS:g} = {allow:.0f} psi. ACI 360R suggests safety factors of about 1.7 to 2.0 for moving wheel loads and 1.4 to 2.0+ for rack posts.",
                      "Edge and corner stresses assume a free edge; the load transfer input reduces them for doweled or keyed joints.",
                      "Shrinkage, curling, joint spacing and subgrade settlement are not checked."]}


# ---------------------------------------------------------------- beam on elastic foundation
def boef(model):
    L = num(model.get("length"), "Beam length", 0.5, 2000) * 12
    bw = num(model.get("width"), "Beam width on the soil", 1, default=24)
    E = num(model.get("E"), "E", 1, 1e6, default=3605)
    I = num(model.get("I"), "I", 1e-3, 1e12, default=bw * num(model.get("depth"), "Beam depth", 1, default=18) ** 3 / 12)
    ks = num(model.get("ks"), "Subgrade modulus", 1, 5000, default=100)       # pci
    wself = num(model.get("w"), "Uniform load", default=0) / 12                 # klf -> k/in
    tensionless = bool(model.get("tensionless", True))
    ne = 200
    le = L / ne
    nn = ne + 1
    K = np.zeros((2 * nn, 2 * nn))
    c = E * I / le ** 3
    ke = c * np.array([[12, 6 * le, -12, 6 * le], [6 * le, 4 * le * le, -6 * le, 2 * le * le], [-12, -6 * le, 12, -6 * le], [6 * le, 2 * le * le, -6 * le, 4 * le * le]])
    for e in range(ne):
        K[2 * e:2 * e + 4, 2 * e:2 * e + 4] += ke
    kn = np.full(nn, ks / 1000 * bw * le)              # kip/in per node
    kn[0] *= 0.5; kn[-1] *= 0.5
    F = np.zeros(2 * nn)
    wn = np.full(nn, wself * le); wn[0] *= 0.5; wn[-1] *= 0.5
    F[0::2] -= wn
    total = wself * L
    for i, p in enumerate(model.get("loads") or []):
        x = num(p.get("x"), f"Load {i + 1} location", 0, L / 12) * 12
        j = int(round(x / le))
        P, M = num(p.get("P") or 0, f"Load {i + 1} P"), num(p.get("M") or 0, f"Load {i + 1} M")
        F[2 * j] -= P
        F[2 * j + 1] += M * 12
        total += P
    if not np.any(F):
        raise DesignError("Enter at least one load.")
    active = np.ones(nn, bool)
    for _ in range(60):
        Kt = K.copy()
        idx = np.arange(nn) * 2
        Kt[idx, idx] += np.where(active, kn, kn * 1e-9)
        u = np.linalg.solve(Kt, F)
        v = -u[0::2]                                   # + down
        new = v > 0 if tensionless else active
        if np.array_equal(new, active):
            break
        active = new
    else:
        if tensionless:
            raise DesignError("The lift-off iteration did not settle. Check the loads: the beam may be unstable on a tensionless foundation.")
    if tensionless and not active.any():
        raise DesignError("The loads lift the whole beam off the soil.")
    q = np.where(active, ks * v * 144, 0.0)                      # pci × in = psi → psf
    # member forces from the element end forces
    Mx, Vx = np.zeros(nn), np.zeros(nn)
    for e in range(ne):
        f = ke @ u[2 * e:2 * e + 4]
        vi, mi, vj, mj = f[0], -f[1], -f[2], f[3]
        if e == 0 or abs(vi) > abs(Vx[e]):
            Vx[e] = vi
        if e == 0 or abs(mi) > abs(Mx[e]):
            Mx[e] = mi
        Vx[e + 1], Mx[e + 1] = vj, mj
    x = np.linspace(0, L / 12, nn)
    qa = num(model.get("q_allow"), "Allowable soil pressure", 0, default=2000)
    checks = [check("Soil bearing pressure", float(q.max()), qa, "Winkler foundation", "psf", f"at x = {x[int(np.argmax(q))]:.2f} ft")]
    lam = (ks / 1000 * bw / (4 * E * I)) ** 0.25
    lift = float((~active).sum() / nn)
    notes = ["Beam on independent linear soil springs (Winkler model): pressure = subgrade modulus × settlement. Loads and pressures are at one load level (service for soil bearing).",
             f"Characteristic length 1/λ = {1 / lam / 12:.2f} ft (λ = [k b / 4EI]^¼). A beam longer than about π/λ = {math.pi / lam / 12:.1f} ft between loads behaves as flexible.",
             "Sagging moment is positive (tension at the bottom of the beam)."]
    if lift > 0 and wself <= 0:
        notes.append("Lift-off with no uniform load entered: include the beam's self weight in the uniform load for a realistic result.")
    if lift > 0:
        notes.append(f"{lift * 100:.0f}% of the beam length lifts off the soil; the soil carries no tension there.")
    return {"ok": all(c["ok"] for c in checks), "dcr": checks[0]["dcr"], "checks": checks, "q_max": float(q.max()), "q_min": float(q.min()),
            "M_max": float(Mx.max() / 12), "M_min": float(Mx.min() / 12), "V_max": float(np.abs(Vx).max()), "defl_max": float(v.max()), "defl_min": float(v.min()),
            "total_load": float(total), "soil_resultant": float((np.where(active, kn * v, 0.0)).sum()), "lambda_L": float(lam * L), "uplift_fraction": lift,
            "diagrams": {"x": [round(float(t), 3) for t in x], "q": [round(float(t), 1) for t in q], "M": [round(float(t) / 12, 3) for t in Mx],
                         "V": [round(float(t), 3) for t in Vx], "d": [round(float(t), 5) for t in v]},
            "notes": notes}
