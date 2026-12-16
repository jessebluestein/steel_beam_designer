"""General plane frame and truss analysis: any joints, members, supports and end releases.

Joints are numbered from 1 in the order entered. Coordinates in ft (x to the right, y up).
Loads carry an ASCE 7 load type and are combined with the ASCE 7-22 strength or allowable
stress combinations; wind and seismic are run as entered and reversed.

model = {
  "method": "LRFD" | "ASD", "second_order": True, "self_weight": True, "grade": "A992",
  "SDS": 1.0, "rho": 1.0,
  "joints":  [{"x": 0, "y": 0, "support": "free" | "pin" | "fix" | "roller" | "rollerx" | "slide"}],
  "members": [{"i": 1, "j": 2, "shape": "W12x26",            # or "custom" with A (in²), I (in⁴), E (ksi)
               "rel_i": False, "rel_j": False,                # moment release at each end
               "Lb": None,                                     # flexural unbraced length (ft), default = length
               "Ky": 1.0}],                                    # out-of-plane buckling length factor on the length
  "joint_loads":  [{"joint": 2, "type": "W", "Fx": 5, "Fy": 0, "M": 0}],    # kip, kip-ft; Fy positive up
  "member_loads": [{"member": 1, "type": "D", "w": 0.5}],                    # klf along the member, positive down
}
support: pin = x, y held; fix = x, y, rotation held; roller = y held (free to move in x);
rollerx = x held (free to move in y); slide = y and rotation held.

Steel members are checked to AISC 360-22 (compression E, tension D2, flexure F, shear G,
interaction H1-1) with K = 1 in the plane of the frame. Second-order analysis is by geometric
stiffness iteration at the strength level (1.6 × the ASD loads, results divided by 1.6).
"""
from __future__ import annotations

import math

import numpy as np

from . import combos as _combos
from .common import E as E_STEEL, DesignError, check, num
from .frame2d import Frame
from .members import Member

SUPPORTS = {"free": None, "pin": (True, True, False), "fix": (True, True, True), "roller": (False, True, False),
            "rollerx": (True, False, False), "slide": (False, True, True)}
NSEG = 4


def _cb(Mabs):
    n = len(Mabs)
    q = lambda t: float(np.interp(t * (n - 1), np.arange(n), Mabs))
    Mmax = float(np.max(Mabs))
    if Mmax <= 1e-9:
        return 1.0
    return min(3.0, 12.5 * Mmax / (2.5 * Mmax + 3 * q(0.25) + 4 * q(0.5) + 3 * q(0.75)))


def _with_reversal(cs):
    out, seen = [], set()
    for c in cs:
        variants = [c["factors"]]
        for t in ("W", "E"):
            variants += [{**f, t: -f[t]} for f in list(variants) if f.get(t)]
        for f in variants:
            key = tuple(round(f.get(t, 0.0), 6) for t in _combos.LOAD_TYPES)
            if key not in seen:
                seen.add(key)
                out.append({"name": _combos._name(f), "ref": c["ref"], "factors": f})
    return out


def _build(model):
    joints = model.get("joints") or []
    mems = model.get("members") or []
    if len(joints) < 2 or not mems:
        raise DesignError("Enter at least two joints and one member.")
    if len(joints) > 200 or len(mems) > 400:
        raise DesignError("Model is limited to 200 joints and 400 members.")
    fr = Frame()
    pts = []
    for k, j in enumerate(joints):
        x = num(j.get("x"), f"Joint {k + 1} x", -5000, 5000, default=0) * 12
        y = num(j.get("y"), f"Joint {k + 1} y", -5000, 5000, default=0) * 12
        if any(abs(x - a) < 1e-6 and abs(y - b) < 1e-6 for a, b in pts):
            raise DesignError(f"Joint {k + 1} is at the same location as another joint.")
        pts.append((x, y))
        fr.nodes.append((x, y))
        sup = str(j.get("support") or "free")
        if sup not in SUPPORTS:
            raise DesignError(f"Joint {k + 1}: unknown support '{sup}'.")
        if SUPPORTS[sup]:
            fr.support(k, *SUPPORTS[sup])
    if not fr.supports:
        raise DesignError("The model has no supports.")
    grade = model.get("grade") or None
    groups = []
    for k, m in enumerate(mems):
        lab = f"Member {k + 1}"
        i = int(num(m.get("i"), f"{lab} start joint", 1, len(joints))) - 1
        j = int(num(m.get("j"), f"{lab} end joint", 1, len(joints))) - 1
        if i == j:
            raise DesignError(f"{lab} starts and ends at the same joint.")
        L = math.hypot(pts[j][0] - pts[i][0], pts[j][1] - pts[i][1])
        shape = str(m.get("shape") or "custom").strip()
        mem = None
        if shape.lower() == "custom":
            A = num(m.get("A"), f"{lab} area A", 0.01, 1e5)
            I = num(m.get("I"), f"{lab} moment of inertia I", 0.001, 1e8)
            Em = num(m.get("E"), f"{lab} modulus E", 100, 60000, default=E_STEEL)
            name, wplf = f"A = {A:g} in², I = {I:g} in⁴", 0.0
        else:
            mem = Member(shape, grade)
            A, I, Em, name, wplf = mem.A, mem.Ix, E_STEEL, mem.name, mem.W
        ri, rj = bool(m.get("rel_i")), bool(m.get("rel_j"))
        truss = ri and rj
        els = fr.member(i, j, Em, A, I, rel_i=ri, rel_j=rj, nseg=NSEG, tag=k)
        Lb = m.get("Lb")
        Lb = num(Lb, f"{lab} unbraced length", 0, 5000) * 12 if Lb not in (None, "") else L
        groups.append({"id": k + 1, "i": i, "j": j, "L": L, "els": els, "mem": mem, "name": name, "wplf": wplf,
                       "truss": truss, "rel_i": ri, "rel_j": rj, "Lb": Lb,
                       "Ky": num(m.get("Ky"), f"{lab} Ky", 0.1, 10, default=1.0), "A": A, "I": I, "E": Em})
    return fr, groups, pts


def _loads(model, fr, groups):
    """Per load type: nodal loads {node: [Fx, Fy, M]} (kip, kip-in) and element w (kip/in)."""
    by = {}

    def slot(t):
        if t not in _combos.LOAD_TYPES:
            raise DesignError(f"Unknown load type '{t}'.")
        return by.setdefault(t, {"nodal": {}, "w": {}})

    nj = len(model["joints"])
    for k, ld in enumerate(model.get("joint_loads") or []):
        n = int(num(ld.get("joint"), f"Joint load {k + 1}: joint", 1, nj)) - 1
        fx = num(ld.get("Fx"), "Fx", -1e6, 1e6, default=0)
        fy = num(ld.get("Fy"), "Fy", -1e6, 1e6, default=0)
        mz = num(ld.get("M"), "M", -1e6, 1e6, default=0) * 12
        if fx or fy or mz:
            v = slot(str(ld.get("type") or "D"))["nodal"].setdefault(n, [0.0, 0.0, 0.0])
            v[0] += fx
            v[1] += fy
            v[2] += mz
    for k, ld in enumerate(model.get("member_loads") or []):
        g = groups[int(num(ld.get("member"), f"Member load {k + 1}: member", 1, len(groups))) - 1]
        w = num(ld.get("w"), "w", -1e4, 1e4, default=0) / 12
        if w:
            s = slot(str(ld.get("type") or "D"))
            for e in g["els"]:
                s["w"][e] = s["w"].get(e, 0.0) + w
    if model.get("self_weight", True):
        for g in groups:
            if g["wplf"]:
                s = slot("D")
                for e in g["els"]:
                    s["w"][e] = s["w"].get(e, 0.0) + g["wplf"] / 12000
    if not by:
        raise DesignError("No loads on the model.")
    return by


def _solve(fr, by, factors, second_order, alpha=1.0):
    nodal, w = {}, {}
    for t, f in factors.items():
        if not f or t not in by:
            continue
        for n, v in by[t]["nodal"].items():
            a = nodal.setdefault(n, [0.0, 0.0, 0.0])
            for d in range(3):
                a[d] += alpha * f * v[d]
        for e, q in by[t]["w"].items():
            w[e] = w.get(e, 0.0) + alpha * f * q
    r = fr.solve({n: tuple(v) for n, v in nodal.items()}, w, second_order=second_order)
    span = max(max(abs(v) for v in n) for n in fr.nodes) + 1.0
    if not np.all(np.isfinite(r["U"])) or float(np.abs(r["U"][:, :2]).max()) > 10 * span:
        raise DesignError("The model is unstable: it is a mechanism or is missing a support. Check the supports and "
                          "the member end releases.")
    return {"U": r["U"] / alpha, "forces": [f / alpha for f in r["forces"]],
            "R": {n: v / alpha for n, v in r["reactions"].items()}, "w": {e: q / alpha for e, q in w.items()},
            "iterations": r["iterations"]}


def _member_forces(fr, g, r):
    xs_all, M_all, N_all, V_all = [], [], [], []
    x0 = 0.0
    for e in g["els"]:
        f = r["forces"][e]
        xs, Ms = fr.local_moments(e, f, r["w"].get(e, 0.0), npts=5)
        xs_all += list(x0 + xs)
        M_all += list(Ms)
        x0 += fr._geom(e)[0]
        N_all += [f[3], -f[0]]
        V_all += [abs(f[1]), abs(f[4])]
    Ma = np.array(M_all)
    N = max(N_all, key=abs)
    return {"x": np.array(xs_all), "M": Ma, "N": float(N), "V": float(max(V_all))}


def analyze(model: dict) -> dict:
    method = str(model.get("method") or "LRFD").upper()
    if method not in ("LRFD", "ASD"):
        raise DesignError("Method must be LRFD or ASD.")
    second = bool(model.get("second_order", True))
    fr, groups, pts = _build(model)
    by = _loads(model, fr, groups)
    present = set(by)
    st = {"SDS": num(model.get("SDS"), "SDS", 0, 4, default=1.0), "rho": num(model.get("rho"), "ρ", 1.0, 1.5, default=1.0)}
    service = _with_reversal(_combos.service_combos(present, st, gravity_wind_only=False))
    strength = _with_reversal(_combos.strength_combos(present, st)) if method == "LRFD" else service
    alpha = 1.0 if method == "LRFD" else 1.6
    red = 1.0 if method == "LRFD" else 1.5            # φRn / 1.5 = Rn/Ω (φ·Ω = 1.5 for every limit state used)

    runs = [_solve(fr, by, c["factors"], second, alpha) for c in strength]
    svc = runs if method == "ASD" else [_solve(fr, by, c["factors"], False) for c in service]
    case_runs = {t: _solve(fr, by, {t: 1.0}, False) for t in sorted(present, key=_combos.LOAD_TYPES.index)}

    # ---- members
    members, checks = [], []
    for g in groups:
        fs = [_member_forces(fr, g, r) for r in runs]
        Nt = max(max(f["N"] for f in fs), 0.0)
        Nc = max(max(-f["N"] for f in fs), 0.0)
        Vm = max(f["V"] for f in fs)
        Mpos = max(max(float(f["M"].max()) for f in fs), 0.0)
        Mneg = max(max(float(-f["M"].min()) for f in fs), 0.0)
        row = {"id": g["id"], "i": g["i"] + 1, "j": g["j"] + 1, "L": g["L"] / 12, "section": g["name"], "truss": g["truss"],
               "rel_i": g["rel_i"], "rel_j": g["rel_j"], "T": round(Nt, 6), "C": round(Nc, 6), "V": round(Vm, 6), "M_pos": round(Mpos / 12, 6), "M_neg": round(Mneg / 12, 6),
               "dcr": None, "ok": None}
        mem: Member = g["mem"]
        if mem is not None:
            comp = mem.compression(g["L"], g["Ky"] * (g["Lb"] if g["Lb"] > 0 else 1.0))
            ten = mem.tension()
            sh = mem.shear("x")
            best = None
            for ci, f in enumerate(fs):
                P = f["N"]
                Pc = (comp["phiPn"] if P < 0 else ten["phiPn_y"]) / red
                pr = abs(P) / Pc
                Mabs = np.abs(f["M"])
                Mr = float(Mabs.max())
                if Mr > 0.05 and not g["truss"]:
                    Cb = _cb(Mabs)
                    phiMn = mem.flexure("x", g["Lb"], Cb, "top")["phiMn"] / red
                    mr = Mr / phiMn
                else:
                    Cb, phiMn, mr = 1.0, None, 0.0
                if mr == 0:
                    d, eq = pr, ("E3 / E7" if P < 0 else "D2-1")
                else:
                    d, eq = (pr + 8 / 9 * mr, "H1-1a") if pr >= 0.2 else (pr / 2 + mr, "H1-1b")
                if best is None or d > best["dcr"]:
                    best = {"dcr": d, "eq": eq, "P": P, "Pc": Pc, "M": Mr / 12, "Mc": phiMn / 12 if phiMn else None,
                            "Cb": Cb, "ci": ci}
            vd = Vm / (sh["phiVn"] / red)
            kl = comp["KL_r_max"]
            lim = 200 if Nc > 1e-6 else 300
            row.update(dcr=max(best["dcr"], vd), ok=max(best["dcr"], vd) <= 1.0, eq=best["eq"], Pc=best["Pc"], Mc=best["Mc"],
                       Vc=sh["phiVn"] / red, KL_r=kl, combo=strength[best["ci"]]["name"], gov=best["ci"],
                       phiPn_c=comp["phiPn"] / red, phiPn_t=ten["phiPn_y"] / red)
            note = f"P = {abs(best['P']):.1f} k ({'C' if best['P'] < 0 else 'T'}) vs {best['Pc']:.1f} k"
            if best["Mc"]:
                note += f", M = {best['M']:.1f} vs {best['Mc']:.1f} k-ft (Lb = {g['Lb'] / 12:.1f} ft, Cb = {best['Cb']:.2f})"
            checks.append(check(f"Member {g['id']} {mem.name}, axial{' + flexure' if best['Mc'] else ''} ({row['combo']})",
                                best["dcr"], 1.0, ref=f"AISC 360-22 {best['eq']}", note=note))
            if Vm > 1e-6 and not g["truss"]:
                checks.append(check(f"Member {g['id']} shear", Vm, sh["phiVn"] / red, ref=f"AISC 360-22 {sh['eq']}", unit="kip"))
            if kl > lim:
                checks.append({"name": f"Member {g['id']} slenderness L/r (≤ {lim})", "demand": round(kl, 1), "capacity": lim,
                               "unit": "", "dcr": round(kl / lim, 4), "ok": True, "ref": "AISC 360-22 E2 / D1 user notes",
                               "note": "above the recommended limit (advisory)", "kind": "max"})
        else:
            best = max(range(len(fs)), key=lambda q: max(abs(fs[q]["N"]) / max(Nt, Nc, 1e-9), float(np.abs(fs[q]["M"]).max()) / max(Mpos, Mneg, 1e-9)))
            row["gov"] = best
        f = fs[row["gov"]]
        row["diagram"] = {"x": [round(float(v) / 12, 4) for v in f["x"]], "M": [round(float(v) / 12, 4) for v in f["M"]],
                          "N": round(f["N"], 4), "combo": strength[row["gov"]]["name"]}
        members.append(row)

    # ---- reactions and displacements
    sup = sorted(fr.supports)
    reactions = []
    for n in sup:
        rx, ry, rz = fr.supports[n]
        rows = [{"combo": c["name"], "Rx": float(r["R"][n][0]), "Ry": float(r["R"][n][1]), "M": float(r["R"][n][2]) / 12}
                for c, r in zip(service, svc)]
        cases = {t: {"Rx": float(r["R"][n][0]), "Ry": float(r["R"][n][1]), "M": float(r["R"][n][2]) / 12} for t, r in case_runs.items()}
        reactions.append({"joint": n + 1, "restraint": [rx, ry, rz], "cases": cases, "combos": rows,
                          "Rx_max": max(q["Rx"] for q in rows), "Rx_min": min(q["Rx"] for q in rows),
                          "Ry_max": max(q["Ry"] for q in rows), "Ry_min": min(q["Ry"] for q in rows),
                          "M_max": max(q["M"] for q in rows), "M_min": min(q["M"] for q in rows)})
    nj = len(pts)
    disp = []
    for n in range(nj):
        dx = max((float(r["U"][n][0]) for r in svc), key=abs)
        dy = max((float(r["U"][n][1]) for r in svc), key=abs)
        disp.append({"joint": n + 1, "dx": dx, "dy": dy})
    gi = max(range(len(svc)), key=lambda q: float(np.abs(svc[q]["U"][:, :2]).max()))
    U = svc[gi]["U"]
    shape = []
    for g in groups:
        nodes = [fr.members[g["els"][0]]["i"]] + [fr.members[e]["j"] for e in g["els"]]
        shape.append([[round(fr.nodes[n][0] / 12, 4), round(fr.nodes[n][1] / 12, 4), round(float(U[n][0]), 5), round(float(U[n][1]), 5)]
                      for n in nodes])
    dmax = float(np.abs(U[:, :2]).max())

    # ---- statics check on the governing service run
    sumFy = sum(float(svc[gi]["R"][n][1]) for n in sup)
    sumFx = sum(float(svc[gi]["R"][n][0]) for n in sup)

    designed = [m for m in members if m["dcr"] is not None]
    max_dcr = max((m["dcr"] for m in designed), default=0.0)
    ok = all(c["ok"] for c in checks)
    notes = [
        f"{'Second-order (P-Δ and P-δ, geometric stiffness)' if second else 'First-order'} elastic analysis for the "
        f"{'strength' if method == 'LRFD' else 'allowable stress'} combinations of ASCE 7-22"
        + (", run at 1.6 times the ASD loads with the results divided by 1.6 (AISC 360-22 C2.1)." if second and method == "ASD" else "."),
        "Reactions and joint displacements are from a first-order analysis of the service (allowable stress) combinations."
        if method == "LRFD" else "Reactions and joint displacements are from the same allowable stress combinations.",
        "Wind and seismic loads are run as entered and with their sign reversed.",
        "Steel members are checked with K = 1 in the plane of the frame and Ky times the unbraced length Lb out of plane; "
        "flexure uses the same unbraced length (default the member length) with Cb from the moment diagram.",
        "No stiffness reduction or notional loads are applied: for a design by the direct analysis method include notional "
        "loads as joint loads and review the stiffness reduction of AISC 360-22 C2.3, or use the moment frame module.",
"Members pinned at both ends are checked for axial force only: bending from their own weight or from loads placed "
        "along them is reported but not included in the check.",
                "Member loads act vertically (gravity direction) per foot of member length. Connections, joints, net section and "
        "local effects are not checked. Members without a database shape are analysed but not designed.",
    ]
    if method == "ASD":
        notes.append("Allowable strengths are the LRFD design strengths divided by 1.5 (φ·Ω = 1.5).")
    return {
        "ok": ok, "name": str(model.get("name") or "Frame"), "method": method, "second_order": second,
        "max_dcr": max_dcr, "checks": checks, "members": members, "reactions": reactions, "displacements": disp,
        "combos": [c["name"] for c in strength], "service_combos": [c["name"] for c in service],
        "deflected": {"combo": service[gi]["name"], "shape": shape, "max": dmax},
        "joints": [{"id": k + 1, "x": p[0] / 12, "y": p[1] / 12, "support": str(model["joints"][k].get("support") or "free")}
                   for k, p in enumerate(pts)],
        "statics": {"combo": service[gi]["name"], "sum_Rx": sumFx, "sum_Ry": sumFy},
        "weight": sum(g["wplf"] * g["L"] / 12 for g in groups), "notes": notes,
    }
