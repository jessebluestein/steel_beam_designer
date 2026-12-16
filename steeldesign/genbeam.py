"""General beam analysis for any material: moments, shears, reactions and deflections for a
member with a typed E and I (no design check). Uses the beam finite element model."""
from __future__ import annotations

import numpy as np

from . import beam as _beam
from .combos import strength_combos, service_combos
from .common import DesignError, num


class _Proxy:
    def __init__(self, I, plf):
        self.Ix = self.Iy = I
        self.W = plf
        self.name = "general"


def analyze(model: dict) -> dict:
    E = num(model.get("E"), "Modulus of elasticity E", 1, 1e6, default=29000)
    I = num(model.get("I"), "Moment of inertia I", 1e-4, 1e9, default=100)
    plf = num(model.get("weight"), "Self weight", 0, 1e5, default=0)
    m = _beam.normalize({**model, "shape": "W12x26", "self_weight": plf > 0})
    st = m["settings"]
    st["shear_deformation"], st["axis"] = False, "x"
    fe = _beam._FE(m, _Proxy(I * E / 29000.0, plf))        # the FE model uses E = 29000 ksi
    if not fe.types_present:
        raise DesignError("No loads on the beam.")
    mode = model.get("combos", "asd")
    if mode == "lrfd":
        cs = strength_combos(fe.types_present, st)
    elif mode == "sum":
        cs = [{"name": " + ".join(sorted(fe.types_present)), "ref": "", "factors": {t: 1.0 for t in fe.types_present}}]
    else:
        cs = service_combos(fe.types_present, st, gravity_wind_only=False)
    W, labels = fe.expand(cs)
    Ws, ls = fe.expand(service_combos(fe.types_present, st, gravity_wind_only=False) if mode != "sum" else cs)
    ne = fe.ne
    M = np.concatenate([W @ fe.Mi, W @ fe.Mj], axis=1) / 12       # k-ft
    V = np.concatenate([W @ fe.Vi, W @ fe.Vj], axis=1)
    D = Ws @ fe.defl                                               # in, + down
    xe = np.concatenate([fe.x[:-1], fe.x[1:]]) / 12
    xn = fe.x / 12
    nm = lambda i, L=labels: _beam._label(L[i])

    def ext(A, x, fn, L=labels):
        i = np.unravel_index(fn(A), A.shape)
        return {"value": float(A[i]), "x": float(x[i[1]]), "combo": nm(i[0], L)}

    R = fe.R[[2 * i for i in fe.sup_nodes]]
    Rm = fe.R[[2 * i + 1 for i in fe.sup_nodes]] / 12
    keys = fe.case_keys
    reactions = []
    for j, s in enumerate(m["supports"]):
        by = {}
        for (t, sp), col in zip(keys, range(len(keys))):
            by[t] = by.get(t, 0.0) + float(R[j, col])
        rc = W @ R[j]
        mc = W @ Rm[j]
        reactions.append({"x": s["x"], "type": s["type"], "by_type": {k: round(v, 3) for k, v in by.items()},
                          "R_max": float(rc.max()), "R_min": float(rc.min()), "combo": nm(int(np.argmax(rc))),
                          "M_max": float(mc.max()) if s["type"] == "fixed" else None, "M_min": float(mc.min()) if s["type"] == "fixed" else None})
    spans = []
    for i in range(fe.nspans):
        a, b = fe.bounds[i], fe.bounds[i + 1]
        nodes = np.where((xn >= a - 1e-6) & (xn <= b + 1e-6))[0]
        cols = np.where((xe >= a - 1e-6) & (xe <= b + 1e-6))[0]
        d = D[:, nodes]
        k = np.unravel_index(np.argmax(np.abs(d)), d.shape)
        dv = float(d[k])
        L = (b - a) * 12 * (2 if fe.span_cant[i] else 1)
        spans.append({"span": i + 1, "cantilever": bool(fe.span_cant[i]), "L": b - a, "M_max": float(M[:, cols].max()), "M_min": float(M[:, cols].min()),
                      "V_max": float(np.abs(V[:, cols]).max()), "defl": dv, "defl_x": float(xn[nodes][k[1]]), "defl_combo": nm(k[0], ls),
                      "ratio": (L / abs(dv)) if abs(dv) > 1e-9 else None})
    step = max(1, ne // 240)
    idx = sorted(set(list(range(0, ne, step)) + [ne - 1]))
    dg = {"x": [], "M_max": [], "M_min": [], "V_max": [], "V_min": []}
    for e in idx:
        for xv, col in ((fe.x[e] / 12, e), (fe.x[e + 1] / 12, ne + e)):
            dg["x"].append(round(float(xv), 4))
            dg["M_max"].append(round(float(M[:, col].max()), 3)); dg["M_min"].append(round(float(M[:, col].min()), 3))
            dg["V_max"].append(round(float(V[:, col].max()), 3)); dg["V_min"].append(round(float(V[:, col].min()), 3))
    nstep = max(1, len(xn) // 240)
    dg["xd"] = [round(float(v), 4) for v in xn[::nstep]]
    dg["D_max"] = [round(float(v), 5) for v in D.max(axis=0)[::nstep]]
    dg["D_min"] = [round(float(v), 5) for v in D.min(axis=0)[::nstep]]
    table = [{"combo": nm(i), "M_max": float(M[i].max()), "M_min": float(M[i].min()), "V_max": float(np.abs(V[i]).max()),
              "R": [float(v) for v in (W[i] @ R.T)]} for i in range(len(labels))]
    return {
        "ok": True, "E": E, "I": I, "EI": E * I, "mode": mode, "length": m["length"], "supports": m["supports"],
        "M_pos": ext(M, xe, np.argmax), "M_neg": ext(M, xe, np.argmin), "V": ext(np.abs(V), xe, np.argmax),
        "defl": ext(D, xn, np.argmax, ls), "defl_up": ext(-D, xn, np.argmax, ls),
        "reactions": reactions, "spans": spans, "combos": table[:60], "diagrams": dg,
        "notes": ["Linear elastic analysis of a prismatic member; no strength or code check is made.",
                  "Moments and shears use the selected combination set; deflections always use service-level (ASD) combinations"
                  + (" (here the plain sum of all loads)." if mode == "sum" else "."),
                  "Live load types listed in the pattern setting are skipped span by span on continuous beams."],
    }
