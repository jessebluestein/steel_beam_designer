"""Steel moment frames and braced frames: second-order analysis by the Direct Analysis
Method (AISC 360-22 Chapter C), AISC 360 member checks, wind and seismic drift.

Geometry: regular bays (widths) and stories (heights, bottom up). Each story has a column
shape, a beam shape (beams at the top of the story) and, for braced frames, a brace shape.

Moment frame: beams rigidly connected to columns; bases fixed or pinned.
Braced frame: beams and braces pinned at both ends; columns continuous through floors with
pinned bases. Brace layouts per braced bay: X (two diagonals connected where they cross at mid
height, so Lc = L/2 by default; turn x_brace_half off for Lc = L), chevron (inverted V meeting at mid-span of the beam above) or a single diagonal.

Loads per level (top of each story): beam gravity loads (klf) by type; leaning gravity (kip,
the gravity load on columns outside the frame that leans on it for stability); lateral W and
E story forces (kip, strength level, applied equally to the frame's nodes at the level).

Direct Analysis Method (C2): 0.8τb flexural and 0.8 axial stiffness, notional loads
0.002·Yi in gravity-only combinations (all combinations if Δ2nd/Δ1st > 1.7), rigorous
second-order analysis with P-Δ and P-δ (columns subdivided), K = 1.
"""
from __future__ import annotations

import math

import numpy as np

from . import shapes as shapedb
from .combos import service_combos, strength_combos, transient_combos
from .common import E, DesignError, check, num
from .frame2d import Frame
from .members import PHI_B, Member

TYPES = ("D", "L", "Lr", "S", "W", "E")
GRAVITY = ("D", "L", "Lr", "S")


def _f(v, d=0.0):
    return d if v in (None, "") else float(v)


# ---------------------------------------------------------------- input
def normalize(model: dict) -> dict:
    kind = model.get("kind") or "moment"
    if kind not in ("moment", "braced"):
        raise DesignError("Frame kind must be 'moment' or 'braced'.")
    bays = [num(b, "Bay width", 4, 120) for b in (model.get("bays") or [])]
    if not bays:
        raise DesignError("Add at least one bay.")
    if len(bays) > 6:
        raise DesignError("At most 6 bays.")
    stories = model.get("stories") or []
    if not stories:
        raise DesignError("Add at least one story.")
    if len(stories) > 8:
        raise DesignError("At most 8 stories.")
    st = []
    for k, s in enumerate(stories):
        lv = f"Level {k + 1}"
        row = {"height": num(s.get("height"), f"{lv} story height", 6, 40),
               "column": str(s.get("column") or "W12x53"), "beam": str(s.get("beam") or "W18x35"),
               "brace": str(s.get("brace") or "HSS6x6x3/8"),
               "W": _f(s.get("W")), "E": _f(s.get("E")),
               "lean": {t: _f((s.get("lean") or {}).get(t)) for t in GRAVITY},
               "w": {t: _f((s.get("w") or {}).get(t)) for t in GRAVITY}}
        for t in GRAVITY:
            if row["w"][t] < 0 or row["lean"][t] < 0:
                raise DesignError(f"{lv}: gravity loads must be zero or positive.")
        st.append(row)
    braced_bays = model.get("braced_bays")
    if braced_bays in (None, "", []):
        braced_bays = [len(bays) // 2]
    braced_bays = sorted({int(b) for b in braced_bays})
    if kind == "braced" and any(b < 0 or b >= len(bays) for b in braced_bays):
        raise DesignError("Braced bay index out of range.")
    s = model.get("settings") or {}
    settings = {
        "base": s.get("base") or ("fixed" if kind == "moment" else "pinned"),
        "layout": s.get("layout") or "X",
        "SDS": _f(s.get("SDS"), 1.0), "rho": _f(s.get("rho"), 1.3), "seismic_factor": "rho",
        "L_companion": _f(s.get("L_companion"), 1.0),
        "Cd": _f(s.get("Cd"), 5.5 if kind == "moment" else 5.0), "Ie": _f(s.get("Ie"), 1.0),
        "seismic_drift": _f(s.get("seismic_drift"), 0.020),
        "wind_drift_factor": _f(s.get("wind_drift_factor"), 0.7),
        "wind_drift_limit": _f(s.get("wind_drift_limit"), 400),
        "beam_Lb": _f(s.get("beam_Lb"), 0.0),
        "defl_limit_LL": _f(s.get("defl_limit_LL"), 360), "defl_limit_TL": _f(s.get("defl_limit_TL"), 240),
        "snow_service_factor": _f(s.get("snow_service_factor"), 0.7),           # ft, 0 = full span (Cb from diagram)
        "x_brace_half": bool(s.get("x_brace_half", True)),
        "self_weight": bool(s.get("self_weight", True)),
        "column_grade": s.get("column_grade") or None, "beam_grade": s.get("beam_grade") or None,
        "brace_grade": s.get("brace_grade") or None,
    }
    if settings["layout"] not in ("X", "chevron", "diagonal"):
        raise DesignError("Brace layout must be X, chevron or diagonal.")
    if settings["base"] not in ("fixed", "pinned"):
        raise DesignError("Base must be fixed or pinned.")
    if kind == "braced" and settings["base"] == "fixed":
        settings["base"] = "pinned"
    return {"kind": kind, "name": str(model.get("name") or ("MF-1" if kind == "moment" else "BF-1")),
            "level": str(model.get("level") or ""), "bays": bays, "stories": st, "braced_bays": braced_bays,
            "settings": settings}


# ---------------------------------------------------------------- model building
class _Model:
    NSEG_COL = 4
    NSEG_BEAM = 4

    def __init__(self, m: dict, mems: dict):
        self.m = m
        self.f = Frame()
        f, st = self.f, m["settings"]
        xs = np.concatenate([[0], np.cumsum(m["bays"])]) * 12
        ys = np.concatenate([[0], np.cumsum([s["height"] for s in m["stories"]])]) * 12
        self.xs, self.ys = xs, ys
        self.grid = [[f.node(x, y) for x in xs] for y in ys]
        for n in self.grid[0]:
            f.support(n, True, True, st["base"] == "fixed")
        self.groups = []         # design members: {type, story, label, elements, mem, L, ...}
        moment = m["kind"] == "moment"
        for k, s in enumerate(m["stories"]):
            col, bm = mems[("column", k)], mems[("beam", k)]
            for c, x in enumerate(xs):
                ids = f.member(self.grid[k][c], self.grid[k + 1][c], E, col.A, col.Ix, nseg=self.NSEG_COL)
                self.groups.append({"type": "column", "story": k, "line": c, "label": f"C{c + 1}-{k + 1}",
                                    "elements": ids, "mem": col, "L": s["height"] * 12, "w": 0.0})
            for b in range(len(m["bays"])):
                i, j = self.grid[k + 1][b], self.grid[k + 1][b + 1]
                chevron_here = (m["kind"] == "braced" and st["layout"] == "chevron" and b in m["braced_bays"])
                rel = not moment
                if chevron_here:
                    mid = f.node((xs[b] + xs[b + 1]) / 2, ys[k + 1])
                    ids = f.member(i, mid, E, bm.A, bm.Ix, rel_i=rel, nseg=2) + \
                        f.member(mid, j, E, bm.A, bm.Ix, rel_j=rel, nseg=2)
                    self._chev_mid = getattr(self, "_chev_mid", {})
                    self._chev_mid[(k, b)] = mid
                else:
                    ids = f.member(i, j, E, bm.A, bm.Ix, rel_i=rel, rel_j=rel, nseg=self.NSEG_BEAM)
                w_sw = bm.W / 1000 / 12 if st["self_weight"] else 0.0
                self.groups.append({"type": "beam", "story": k, "bay": b, "label": f"B{k + 1}-{b + 1}",
                                    "elements": ids, "mem": bm, "L": m["bays"][b] * 12, "w_sw": w_sw})
            if m["kind"] == "braced":
                br = mems[("brace", k)]
                for b in m["braced_bays"]:
                    x0, x1 = xs[b], xs[b + 1]
                    bot_l, bot_r = self.grid[k][b], self.grid[k][b + 1]
                    top_l, top_r = self.grid[k + 1][b], self.grid[k + 1][b + 1]
                    if st["layout"] == "X":
                        pairs = [(bot_l, top_r, "/"), (bot_r, top_l, "\\")]
                    elif st["layout"] == "chevron":
                        mid = self._chev_mid[(k, b)]
                        pairs = [(bot_l, mid, "/"), (bot_r, mid, "\\")]
                    else:
                        pairs = [(bot_l, top_r, "/")]
                    for n, (a, c2, sym) in enumerate(pairs):
                        ids = f.member(a, c2, E, br.A, br.Ix, rel_i=True, rel_j=True, nseg=1)
                        (xa, ya), (xc, yc) = f.nodes[a], f.nodes[c2]
                        L = math.hypot(xc - xa, yc - ya)
                        self.groups.append({"type": "brace", "story": k, "bay": b, "label": f"BR{k + 1}-{b + 1}{'ab'[n] if len(pairs) > 1 else ''}",
                                            "elements": ids, "mem": br, "L": L, "w_sw": 0.0, "sym": sym})
        # leaning column: pinned links from the frame's right column line
        lean = any(sum(s["lean"].values()) > 0 for s in m["stories"])
        self.lean_nodes = []
        if lean:
            xl = xs[-1] + 120
            prev = f.node(xl, 0)
            f.support(prev, True, True, False)
            for k in range(len(m["stories"])):
                n = f.node(xl, ys[k + 1])
                f.member(prev, n, E, 1e4, 1e-3, rel_i=True, rel_j=True)
                f.member(self.grid[k + 1][-1], n, E, 1e4, 1e-3, rel_i=True, rel_j=True)
                self.lean_nodes.append(n)
                prev = n
        # element → group
        self.el_group = {}
        for g, grp in enumerate(self.groups):
            for e in grp["elements"]:
                self.el_group[e] = g

    # unit load vectors for one load type
    def loads(self, factors: dict, notional_dir=0.0, notional_all=False):
        m, f = self.m, self.f
        nodal, wl = {}, {}
        Y = []  # gravity per level (kip) for notional loads

        def add(n, fx=0.0, fy=0.0):
            a = nodal.get(n, (0.0, 0.0, 0.0))
            nodal[n] = (a[0] + fx, a[1] + fy, a[2])

        fD = factors.get("D", 0.0)
        for k, s in enumerate(m["stories"]):
            Yk = 0.0
            for g in self.groups:
                if g["story"] != k:
                    continue
                if g["type"] == "beam":
                    w = sum(factors.get(t, 0.0) * s["w"][t] for t in GRAVITY) / 12 + fD * g["w_sw"]
                    for e in g["elements"]:
                        wl[e] = wl.get(e, 0.0) + w
                    Yk += w * g["L"]
                elif m["settings"]["self_weight"]:
                    P = fD * g["mem"].W / 1000 * g["L"] / 12
                    el = f.members[g["elements"][-1]]
                    add(el["j"], fy=-P / 2 if g["type"] == "brace" else -P)
                    if g["type"] == "brace":
                        add(f.members[g["elements"][0]]["i"], fy=-P / 2)
                    Yk += P
            lean = sum(factors.get(t, 0.0) * s["lean"][t] for t in GRAVITY)
            if lean:
                add(self.lean_nodes[k], fy=-lean)
                Yk += lean
            Y.append(Yk)
            top = self.grid[k + 1]
            H = factors.get("W", 0.0) * s["W"] + factors.get("E", 0.0) * s["E"]
            for n in top:
                add(n, fx=H / len(top))
        lat = any(factors.get(t, 0.0) for t in ("W", "E"))
        if notional_dir and (not lat or notional_all):
            for k, n in enumerate(self.grid[1:]):
                Nk = 0.002 * Y[k] * notional_dir
                for nn in n:
                    add(nn, fx=Nk / len(n))
        return nodal, wl, Y


# ---------------------------------------------------------------- combos
def _combos(m):
    present = {"D"}
    for s in m["stories"]:
        for t in GRAVITY:
            if s["w"][t] or s["lean"][t]:
                present.add(t)
        if s["W"]:
            present.add("W")
        if s["E"]:
            present.add("E")
    st = dict(m["settings"])
    cs = strength_combos(present, st)
    out = []
    for c in cs:
        f = c["factors"]
        lat = f.get("W", 0) or f.get("E", 0)
        if f.get("W"):
            out.append({**c, "dir": 1, "name": c["name"] + " →"})
            out.append({**c, "factors": {**f, "W": -f["W"]}, "dir": -1, "name": c["name"] + " ←"})
        elif f.get("E"):
            out.append({**c, "dir": 1 if f["E"] > 0 else -1, "name": c["name"].replace("+ -", "− ") + (" →" if f["E"] > 0 else " ←")})
        else:
            out.append({**c, "dir": 0})
    return out, present


# ---------------------------------------------------------------- analysis
def _members(m):
    st = m["settings"]
    mems = {}
    for k, s in enumerate(m["stories"]):
        mems[("column", k)] = Member(s["column"], st["column_grade"])
        mems[("beam", k)] = Member(s["beam"], st["beam_grade"])
        if m["kind"] == "braced":
            mems[("brace", k)] = Member(s["brace"], st["brace_grade"])
    for (t, k), mem in mems.items():
        if t in ("column", "beam") and mem.family not in ("W", "HP", "M", "S", "HSS", "HSSR", "PIPE"):
            raise DesignError(f"{mem.name}: {t}s must be W, HP, M, S, HSS or pipe shapes.")
    return mems


def _run(M: _Model, factors, ndir, notional_all, tau=None, second_order=True, dam=True):
    nodal, wl, Y = M.loads(factors, ndir, notional_all)
    stiff = 1.0
    if dam:
        stiff = {e: 0.8 * (tau.get(M.el_group.get(e), 1.0) if tau else 1.0) for e in range(len(M.f.members))}
    r = M.f.solve(nodal, wl, second_order=second_order, stiff=stiff)
    return r, wl, Y


def _group_forces(M: _Model, r, wl):
    """Per design member: axial (tension +), max |M|, moment diagram, shear."""
    out = []
    for g in M.groups:
        xs_all, M_all, N_all, V_all = [], [], [], []
        x0 = 0.0
        for e in g["elements"]:
            f = r["forces"][e]
            w = wl.get(e, 0.0)
            xs, Ms = M.f.local_moments(e, f, w, npts=5)
            xs_all += list(x0 + xs)
            M_all += list(Ms)
            L = M.f._geom(e)[0]
            x0 += L
            N_all += [f[3], -f[0]]
            V_all += [abs(f[1]), abs(f[4])]
        Ma = np.array(M_all)
        out.append({"x": np.array(xs_all), "M": Ma, "N": float(np.mean(N_all)), "Nmin": float(min(N_all)),
                    "V": float(max(V_all)), "Mmax": float(np.abs(Ma).max()),
                    "Mi": float(Ma[0]), "Mj": float(Ma[-1])})
    return out


def _cb(Mabs):
    """AISC F1-1 from a moment diagram sampled along the unbraced length."""
    n = len(Mabs)
    q = lambda t: float(np.interp(t * (n - 1), np.arange(n), Mabs))
    Mmax = float(np.max(Mabs))
    if Mmax <= 1e-9:
        return 1.0
    return min(3.0, 12.5 * Mmax / (2.5 * Mmax + 3 * q(0.25) + 4 * q(0.5) + 3 * q(0.75)))


def _member_checks(M: _Model, gf: list, combos: list, m: dict, only=None, mems=None):
    """AISC 360 checks for every design member over all combinations.

    only: restrict to these group indices; mems: {group index: Member} overrides (sizing).
    """
    st = m["settings"]
    res = []
    for gi, g in enumerate(M.groups):
        if only is not None and gi not in only:
            continue
        mem: Member = (mems or {}).get(gi, g["mem"])
        L = g["L"]
        rows = []
        if g["type"] == "brace":
            Lc = L * (0.5 if (st["layout"] == "X" and st["x_brace_half"]) else 1.0)
            comp = mem.compression(Lc, Lc)
            ten = mem.tension()
            for ci, c in enumerate(combos):
                N = gf[ci][gi]["N"]
                cap = comp["phiPn"] if N < 0 else ten["phiPn"]
                rows.append({"ci": ci, "P": N, "Mx": 0.0, "dcr": abs(N) / cap, "eq": "E3 / E7" if N < 0 else "D2",
                             "cap": cap})
            gov = max(rows, key=lambda r: r["dcr"])
            kl = comp["KL_r_max"]
            checks = [
                check(f"Brace compression ({combos[max((r for r in rows if r['P'] < 0), key=lambda r: -r['P'], default=gov)['ci']]['name']})",
                      max([-r["P"] for r in rows if r["P"] < 0], default=0.0), comp["phiPn"], ref=f"AISC 360-22 {comp['eq_fcr']} ({comp['mode']})", unit="kip"),
                check(f"Brace tension, gross yield ({combos[max(rows, key=lambda r: r['P'])['ci']]['name']})",
                      max([r["P"] for r in rows if r["P"] > 0], default=0.0), ten["phiPn_y"], ref="AISC 360-22 D2-1", unit="kip",
                      note="Net section rupture and block shear belong to the connection design."),
                {"name": "Brace slenderness Lc/r (≤ 200)", "demand": round(kl, 1), "capacity": 200, "unit": "",
                 "dcr": round(kl / 200, 4), "ok": kl <= 200, "ref": "AISC 360-22 E2", "note": "", "kind": "max"},
            ]
            res.append({"group": gi, "label": g["label"], "type": g["type"], "shape": mem.name, "story": g["story"],
                        "L": L / 12, "Lc": Lc / 12, "checks": checks,
                        "dcr": max(c["dcr"] for c in checks), "gov_combo": combos[gov["ci"]]["name"],
                        "phiPn": comp["phiPn"], "phiTn": ten["phiPn"]})
            continue
        # beams and columns: H1-1 with second-order forces (DAM, K = 1)
        is_beam = g["type"] == "beam"
        Lb_neg = (st["beam_Lb"] * 12 if st["beam_Lb"] > 0 else L) if is_beam else L
        comp = mem.compression(L, Lb_neg if is_beam else L)
        ten = mem.tension()
        shear = mem.shear("x")
        Py = mem.Fy * mem.A
        phiMp = mem.flexure("x", 0.0, 1.0, "top")["phiMn"] if is_beam else None
        for ci, c in enumerate(combos):
            fr = gf[ci][gi]
            P = fr["N"]
            Mv = fr["M"]
            Mabs = np.abs(Mv)
            Pc = comp["phiPn"] if P < 0 else ten["phiPn"]
            pr = abs(P) / Pc
            cands = []
            if is_beam:
                # top flange braced by the floor: sagging moment uses Lb = 0; hogging puts the
                # bottom flange in compression over Lb (bottom flange bracing, default full span)
                Mp_ = float(max(Mv.max(), 0.0))
                Mn_ = float(max(-Mv.min(), 0.0))
                if Mp_ > 0:
                    cands.append((Mp_, phiMp, 0.0, 1.0))
                if Mn_ > 0:
                    Cb = _cb(Mabs) if st["beam_Lb"] <= 0 else 1.0       # F1-1 with absolute values
                    cands.append((Mn_, mem.flexure("x", Lb_neg, Cb, "bottom")["phiMn"], Lb_neg, Cb))
                if not cands:
                    cands.append((0.0, phiMp, 0.0, 1.0))
            else:
                Cb = _cb(Mabs)
                cands.append((float(Mabs.max()), mem.flexure("x", L, Cb, "top")["phiMn"], L, Cb))
            best = None
            for Mr, phiMn, Lb, Cb in cands:
                mr = Mr / phiMn
                dcr, eq = (pr + 8 / 9 * mr, "H1-1a") if pr >= 0.2 else (pr / 2 + mr, "H1-1b")
                if best is None or dcr > best[0]:
                    best = (dcr, eq, Mr, phiMn, Lb, Cb)
            dcr, eq, Mr, phiMn, Lb, Cb = best
            rows.append({"ci": ci, "P": P, "Mx": Mr / 12, "dcr": dcr, "eq": eq, "Cb": Cb, "phiMn": phiMn / 12,
                         "Pc": Pc, "V": fr["V"], "Lb": Lb / 12, "alphaP_Py": max(0.0, -P) / Py})
        gov = max(rows, key=lambda r: r["dcr"])
        vgov = max(rows, key=lambda r: r["V"])
        checks = [
            check(f"Combined axial + flexure ({combos[gov['ci']]['name']})", gov["dcr"], 1.0, ref=f"AISC 360-22 Eq. {gov['eq']}",
                  note=f"Pu = {abs(gov['P']):.1f} k ({'C' if gov['P'] < 0 else 'T'}), Mu = {gov['Mx']:.1f} k-ft, "
                       f"φPn = {gov['Pc']:.0f} k, φMn = {gov['phiMn']:.0f} k-ft (" + (f"Lb = {gov['Lb']:.1f} ft, Cb = {gov['Cb']:.2f}" if gov["Lb"] > 0 else "braced flange") + ")"),
            check(f"Shear ({combos[vgov['ci']]['name']})", vgov["V"], shear["phiVn"], ref=f"AISC 360-22 {shear['eq']}", unit="kip"),
        ]
        res.append({"group": gi, "label": g["label"], "type": g["type"], "shape": mem.name, "story": g["story"],
                    "L": L / 12, "checks": checks, "dcr": max(c["dcr"] for c in checks),
                    "gov_combo": combos[gov["ci"]]["name"], "Pu": gov["P"], "Mu": gov["Mx"], "phiPn": comp["phiPn"],
                    "phiMn": gov["phiMn"], "phiVn": shear["phiVn"], "tau_max": max(r["alphaP_Py"] for r in rows)})
    return res


def _drifts(M: _Model, m):
    """Wind drift (second-order, nominal stiffness) and seismic drift (ASCE 7 12.8.6/12.8.7)."""
    st = m["settings"]
    hs = [s["height"] * 12 for s in m["stories"]]
    out = {"wind": None, "seismic": None}
    left = [row[0] for row in M.grid]

    def story_drift(r):
        U = r["U"]
        xs = [float(np.mean([U[n][0] for n in row])) for row in M.grid]
        return xs, [xs[k + 1] - xs[k] for k in range(len(hs))]

    if any(s["W"] for s in m["stories"]):
        fac = {"D": 1.0, "L": 0.5, "W": st["wind_drift_factor"]}
        nodal, wl, _ = M.loads(fac)
        r = M.f.solve(nodal, wl, second_order=True, stiff=1.0)
        disp, dr = story_drift(r)
        rows = []
        for k, h in enumerate(hs):
            allow = h / st["wind_drift_limit"]
            rows.append({"story": k + 1, "h": h / 12, "disp": disp[k + 1], "drift": dr[k], "allow": allow,
                         "ratio": h / abs(dr[k]) if abs(dr[k]) > 1e-9 else None, "dcr": abs(dr[k]) / allow})
        out["wind"] = {"combo": f"D + 0.5L + {st['wind_drift_factor']:g}W (second order, nominal stiffness)", "stories": rows,
                       "limit": st["wind_drift_limit"], "dcr": max(r["dcr"] for r in rows),
                       "shape": [[float(v) for v in r["U"][n][:2]] for n in range(len(M.f.nodes))]}
    if any(s["E"] for s in m["stories"]):
        nodal, wl, _ = M.loads({"E": 1.0})
        r = M.f.solve(nodal, wl, second_order=False, stiff=1.0)
        disp, dr = story_drift(r)
        Cd, Ie = st["Cd"], st["Ie"]
        # gravity above each story for the stability coefficient (D + L, unfactored)
        _, _, Y = M.loads({"D": 1.0, "L": 1.0, "Lr": 1.0, "S": 1.0})
        rows = []
        n = len(hs)
        for k, h in enumerate(hs):
            delta = Cd * dr[k] / Ie
            # 12.12.1.1: moment frames in SDC D-F use Δa/ρ (applied here for all moment frames)
            allow = st["seismic_drift"] * h / (st["rho"] if m["kind"] == "moment" else 1.0)
            Px = sum(Y[k:])
            Vx = sum(s["E"] for s in m["stories"][k:])
            theta = Px * abs(delta) * Ie / (Vx * h * Cd) if Vx > 0 else 0.0
            theta_max = min(0.25, 0.5 / Cd)
            amp = 1.0 / (1.0 - theta) if 0.10 < theta < 1.0 else 1.0     # 12.8.7
            delta *= amp
            rows.append({"story": k + 1, "h": h / 12, "delta_xe": dr[k], "drift": delta, "allow": allow, "amp": amp,
                         "dcr": abs(delta) / allow, "theta": theta, "theta_max": theta_max, "Px": Px, "Vx": Vx})
        out["seismic"] = {"stories": rows, "Cd": Cd, "Ie": Ie, "limit": st["seismic_drift"],
                          "dcr": max(r["dcr"] for r in rows), "theta_max": max(r["theta"] for r in rows),
                          "shape": [[float(v) for v in r["U"][n][:2]] for n in range(len(M.f.nodes))]}
    return out


def _beam_deflections(M: _Model, m):
    """Service deflection of each beam relative to its end nodes (nominal stiffness, first order)."""
    st = m["settings"]
    present = {"D"} | {t for s in m["stories"] for t in GRAVITY if s["w"][t] or s["lean"][t]}
    sets = {"LL": transient_combos(present, st),
            "TL": [c for c in service_combos(present, st) if not set(c["factors"]) & {"W", "E"}]}
    out = {}
    for kind, combos in sets.items():
        lim = st["defl_limit_LL"] if kind == "LL" else st["defl_limit_TL"]
        for c in combos:
            nodal, wl, _ = M.loads(c["factors"])
            r = M.f.solve(nodal, wl, second_order=False, stiff=1.0)
            U = r["U"]
            for gi, g in enumerate(M.groups):
                if g["type"] != "beam":
                    continue
                ns = [M.f.members[e]["i"] for e in g["elements"]] + [M.f.members[g["elements"][-1]]["j"]]
                x = np.array([M.f.nodes[n][0] for n in ns])
                v = np.array([U[n][1] for n in ns])
                chord = v[0] + (v[-1] - v[0]) * (x - x[0]) / (x[-1] - x[0])
                d = float(np.max(np.abs(v - chord)))
                allow = g["L"] / lim
                rec = out.setdefault(gi, {})
                if kind not in rec or d / allow > rec[kind]["dcr"]:
                    rec[kind] = {"defl": d, "allow": allow, "dcr": d / allow, "combo": c["name"], "limit": lim}
    return out


def analyze(model: dict, diagrams=True, _internal=False):
    m = normalize(model)
    mems = _members(m)
    M = _Model(m, mems)
    combos, present = _combos(m)
    expanded = []
    for c in combos:
        if c["dir"] == 0:
            expanded += [{**c, "ndir": 1, "name": c["name"] + " + N→"}, {**c, "ndir": -1, "name": c["name"] + " + N←"}]
        else:
            expanded.append({**c, "ndir": c["dir"]})
    # B2-type ratio to decide whether notional loads go in every combination (C2.2b(d))
    ratio = 1.0
    for c in expanded:
        if c["dir"]:
            r1, _, _ = _run(M, c["factors"], 0, False, second_order=False)
            r2, _, _ = _run(M, c["factors"], 0, False, second_order=True)
            for k in range(len(m["stories"])):
                d1 = np.mean([r1["U"][n][0] for n in M.grid[k + 1]]) - np.mean([r1["U"][n][0] for n in M.grid[k]])
                d2 = np.mean([r2["U"][n][0] for n in M.grid[k + 1]]) - np.mean([r2["U"][n][0] for n in M.grid[k]])
                if abs(d1) > 1e-6:
                    ratio = max(ratio, abs(d2 / d1))
    notional_all = ratio > 1.7
    gf, iters, Ys = [], 0, []
    tau_used = {}
    for c in expanded:
        tau = {}
        for _ in range(4):                      # τb iteration (C2.3)
            r, wl, Y = _run(M, c["factors"], c["ndir"], notional_all, tau)
            forces = _group_forces(M, r, wl)
            new = {}
            for gi, g in enumerate(M.groups):
                if g["type"] == "brace":
                    continue
                a = max(0.0, -forces[gi]["N"]) / (g["mem"].Fy * g["mem"].A)
                if a > 0.5:
                    new[gi] = 4 * a * (1 - a)
            if new == tau or all(abs(new.get(k, 1) - tau.get(k, 1)) < 1e-3 for k in set(new) | set(tau)):
                break
            tau = new
        for k, v in tau.items():
            tau_used[k] = min(tau_used.get(k, 1.0), v)
        gf.append(forces)
        iters = max(iters, r["iterations"])
        Ys.append(Y)
    checks = _member_checks(M, gf, expanded, m)
    bdef = _beam_deflections(M, m)
    for rr in checks:
        for kind, nm in (("LL", "Live"), ("TL", "Total")):
            d = bdef.get(rr["group"], {}).get(kind)
            if d:
                c = check(f"{nm} load deflection, L/{d['limit']:g} ({d['combo']})", d["defl"], d["allow"], ref="IBC 1604.3", unit="in")
                rr["checks"].append(c)
                rr["dcr"] = max(rr["dcr"], c["dcr"])
    drift = _drifts(M, m)
    all_checks = [c for r in checks for c in r["checks"]]
    gov = max(checks, key=lambda r: r["dcr"])
    dcrs = [gov["dcr"]]
    if drift["wind"]:
        dcrs.append(drift["wind"]["dcr"])
    if drift["seismic"]:
        dcrs.append(drift["seismic"]["dcr"])
        th = drift["seismic"]["theta_max"]
    ok = all(c["ok"] for c in all_checks) and all(d <= 1 + 1e-9 for d in dcrs)
    if drift["seismic"] and any(r["theta"] > r["theta_max"] for r in drift["seismic"]["stories"]):
        ok = False
    # geometry for drawing
    nodes = [[float(x) / 12, float(y) / 12] for x, y in M.f.nodes]
    geo = []
    for g in M.groups:
        f0 = M.f.members[g["elements"][0]]
        f1 = M.f.members[g["elements"][-1]]
        geo.append({"label": g["label"], "type": g["type"], "i": f0["i"], "j": f1["j"], "shape": g["mem"].name,
                    "rel": bool(f0["rel_i"]), "path": [M.f.members[e]["i"] for e in g["elements"]] + [f1["j"]]})
    out = {
        "ok": bool(ok), "kind": m["kind"], "name": m["name"], "model": m,
        "max_dcr": round(max(dcrs), 4), "governing": gov["label"] + " · " + max(gov["checks"], key=lambda c: c["dcr"])["name"],
        "members": checks, "drift": drift, "n_combos": len(expanded),
        "combos": [c["name"] for c in expanded],
        "dam": {"B2_ratio": round(ratio, 3), "notional_all": notional_all, "tau_b": {M.groups[k]["label"]: round(v, 3) for k, v in tau_used.items()},
                "iterations": iters},
        "geometry": {"nodes": nodes, "members": geo, "supports": {str(k): list(v) for k, v in M.f.supports.items()},
                     "lean": len(M.lean_nodes) > 0, "levels": [float(y) / 12 for y in M.ys], "lines": [float(x) / 12 for x in M.xs]},
        "notes": _notes(m, ratio, notional_all),
    }
    if _internal:
        return out, (M, gf, expanded, m, bdef)
    if diagrams:
        dg = []
        for ci, c in enumerate(expanded):
            dg.append([{"x": [round(float(v) / 12, 3) for v in g["x"]], "M": [round(float(v) / 12, 2) for v in g["M"]],
                        "N": round(g["N"], 2)} for g in gf[ci]])
        out["diagrams"] = dg
    return out


def _notes(m, ratio, notional_all):
    st = m["settings"]
    n = [
        "Direct Analysis Method (AISC 360-22 C2): rigorous second-order analysis (P-Δ and P-δ) with 0.8τb EI and 0.8 EA; K = 1 for all members.",
        f"Notional loads 0.002·Yi applied {'in all combinations (Δ2nd/Δ1st = ' + format(ratio, '.2f') + ' > 1.7)' if notional_all else 'in gravity-only combinations, both directions (Δ2nd/Δ1st = ' + format(ratio, '.2f') + ' ≤ 1.7)'}.",
        "ASCE 7-22 LRFD combinations; wind in both directions; L companion factor " + format(st["L_companion"], "g") + ". Live load is not patterned.",
        "Columns braced out of plane at each floor. Beam top flanges braced by the floor (sagging moment at φMp); "
        "hogging moment and beam out-of-plane buckling use the bottom flange unbraced length "
        + (f"{st['beam_Lb']:g} ft." if st["beam_Lb"] > 0 else "(full span, Cb from the moment diagram)."),
        "Lateral story forces are applied equally at each column line of the level.",
    ]
    if m["kind"] == "moment":
        n.append(f"Bases {st['base']}. Beam-column connections fully restrained; panel zone deformation is not modeled.")
        n.append("AISC 341 seismic provisions (strong column / weak beam, RBS or prequalified connections, panel zone, "
                 "width-to-thickness for highly ductile members) are not checked. Use for wind or R = 3 systems, or "
                 "verify AISC 341 separately.")
    else:
        lay = {"X": "X bracing (Lc = half the brace length, braces connected at the crossing)" if st["x_brace_half"] else "X bracing (Lc = full brace length)",
               "chevron": "Chevron (inverted V) bracing meeting at beam mid-span", "diagonal": "Single diagonal bracing"}[st["layout"]]
        n.append(f"{lay}. Beams and braces pinned; columns continuous with pinned bases.")
        n.append("AISC 341 SCBF/OCBF requirements (brace slenderness and compactness, expected-strength unbalanced "
                 "beam loads, connection design for RyFyAg) are not checked.")
    if any(sum(s["lean"].values()) for s in m["stories"]):
        n.append("Leaning gravity loads are carried by a pinned leaning column linked to the frame, so their P-Δ effect is included.")
    return n


# ---------------------------------------------------------------- sizing
def _cands(kind, depth_max=None):
    if kind == "column":
        out = [s for s in shapedb.all_shapes(("W",)) if shapedb.nominal_depth(s) in (8, 10, 12, 14)]
    elif kind == "beam":
        out = [s for s in shapedb.all_shapes(("W",)) if 8 <= shapedb.nominal_depth(s) <= (depth_max or 30)
               and s["bf"] >= 4]
    else:
        out = [s for s in shapedb.all_shapes(("HSS",)) if abs(s["Ht"] - s["B"]) < 1e-6 and s["B"] <= 12
               and s.get("tnom", 0) >= 0.1875 - 1e-6]
    return sorted(out, key=lambda s: (s["W"], -s.get("Ix", 0)))


def design(model: dict, max_iter=6, beam_depth_max=None) -> dict:
    """Lightest member sizes per story (columns, beams, braces) that pass strength and drift.

    Each pass analyzes the frame, then for every story and member type picks the lightest
    candidate whose AISC checks pass under the current second-order forces, and (for the
    members that give the frame its lateral stiffness) whose stiffness grows with any drift
    overstress. Passes repeat until the sizes stop changing.
    """
    m0 = normalize(model)
    model = {**model, "stories": [dict(s) for s in model["stories"]]}
    cands = {t: _cands(t, beam_depth_max) for t in ("column", "beam", "brace")}
    types = ("column", "beam", "brace") if m0["kind"] == "braced" else ("column", "beam")
    stiff_t = ("beam", "column") if m0["kind"] == "moment" else ("brace",)
    seen, passes = set(), 0
    req = {}          # stiffness floors (in⁴ or in²) by (story, type), kept between passes
    for passes in range(1, max_iter + 1):
        r, (M, gf, combos, m, bdef) = analyze(model, diagrams=False, _internal=True)
        changed = False
        for k, s in enumerate(model["stories"]):
            dd = 1.0
            for dkey in ("wind", "seismic"):
                d = r["drift"].get(dkey)
                if d:
                    dd = max(dd, max(row["dcr"] for row in d["stories"] if row["story"] >= k + 1))
            for t in types:
                idx = [gi for gi, g in enumerate(M.groups) if g["type"] == t and g["story"] == k]
                if not idx:
                    continue
                cur = M.groups[idx[0]]["mem"]
                prop = "A" if t == "brace" else "Ix"
                need_stiff = req.get((k, t), 0.0)
                if t in stiff_t and dd > 1.0:
                    need_stiff = max(need_stiff, getattr(cur, prop) * min(dd, 3.0) * 1.03)
                if t == "beam":
                    ddef = max([d["dcr"] for gi in idx for d in bdef.get(gi, {}).values()], default=0.0)
                    if ddef > 0.98:
                        need_stiff = max(need_stiff, cur.Ix * ddef * 1.03)
                req[(k, t)] = need_stiff
                best = None
                for c in cands[t]:
                    if c.get(prop, 0) < need_stiff:
                        continue
                    try:
                        mem = Member(c["shape"], m["settings"][t + "_grade"])
                        res = _member_checks(M, gf, combos, m, only=set(idx), mems={gi: mem for gi in idx})
                    except DesignError:
                        continue
                    if all(all(ch["ok"] for ch in x["checks"]) and x["dcr"] <= 0.98 for x in res):
                        best = c["shape"]
                        break
                if best and best != s[t]:
                    s[t] = best
                    changed = True
        key = tuple((s["column"], s["beam"], s.get("brace")) for s in model["stories"])
        if not changed:
            break
        if key in seen:
            break
        seen.add(key)
    final = analyze(model, diagrams=False)
    return {"stories": [{"column": s["column"], "beam": s["beam"], "brace": s.get("brace")} for s in model["stories"]],
            "ok": final["ok"], "max_dcr": final["max_dcr"], "governing": final["governing"], "passes": passes}
