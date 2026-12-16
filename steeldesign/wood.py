"""Wood beams per the NDS (2018/2024), allowable stress design, with ASCE 7-22 ASD
load combinations. Uses the steel beam module's finite element model (continuous spans,
cantilevers, pattern live load) so any steel beam can be checked, or replaced, in wood.

Materials
  Sawn lumber, Douglas Fir-Larch: dimension lumber and 4x (NDS Supplement Table 4A),
    Beams & Stringers (Table 4D)
  Glued laminated timber 24F-V4 and 24F-V8 DF/DF (Table 5A)
  Structural composite lumber: generic 2.0E LVL and 2.2E PSL. These are typical published
    design values; proprietary products differ, so verify against the product's report.

Checks (all ASD, psi internally)
  bending  fb = M/S ≤ F'b = Fb·CD·CM·Ct·CL·CF (sawn) or ·(lesser of CL, CV) (glulam)
  shear    fv = 1.5V/A ≤ F'v = Fv·CD·CM·Ct
  deflection: live (L/360) and total (L/240) with E'; long-term creep Kcr reported
  bearing  required bearing length at each support from Fc⊥'
"""
from __future__ import annotations

import math

import numpy as np

from . import beam as steel_beam
from .combos import service_combos
from .common import DesignError

E_STEEL = 29000.0

CD = {"D": 0.9, "L": 1.0, "S": 1.15, "Lr": 1.25, "R": 1.25, "W": 1.6, "E": 1.6}

# ---------------------------------------------------------------- reference values (psi)
SAWN = {   # DF-L, Table 4A (2"–4" thick)
    "DF-L Select Structural": {"Fb": 1500, "Fv": 180, "Fc_perp": 625, "E": 1.9e6, "Emin": 690000},
    "DF-L No.1": {"Fb": 1000, "Fv": 180, "Fc_perp": 625, "E": 1.7e6, "Emin": 620000},
    "DF-L No.2": {"Fb": 900, "Fv": 180, "Fc_perp": 625, "E": 1.6e6, "Emin": 580000},
}
TIMBER = {  # DF-L Beams & Stringers, Table 4D
    "DF-L Select Structural B&S": {"Fb": 1600, "Fv": 170, "Fc_perp": 625, "E": 1.6e6, "Emin": 580000},
    "DF-L No.1 B&S": {"Fb": 1350, "Fv": 170, "Fc_perp": 625, "E": 1.6e6, "Emin": 580000},
    "DF-L No.2 B&S": {"Fb": 875, "Fv": 170, "Fc_perp": 625, "E": 1.3e6, "Emin": 470000},
}
GLULAM = {  # Table 5A, DF/DF
    "24F-V4 DF": {"Fb_pos": 2400, "Fb_neg": 1850, "Fv": 265, "Fc_perp": 650, "E": 1.8e6, "Emin": 950000},
    "24F-V8 DF": {"Fb_pos": 2400, "Fb_neg": 2400, "Fv": 265, "Fc_perp": 650, "E": 1.8e6, "Emin": 950000},
}
SCL = {   # generic, typical published values
    "2.0E LVL": {"Fb": 2600, "size_exp": 0.136, "Fv": 285, "Fc_perp": 750, "E": 2.0e6, "Emin": 1016000, "pcf": 42},
    "2.2E PSL": {"Fb": 2900, "size_exp": 0.111, "Fv": 290, "Fc_perp": 625, "E": 2.2e6, "Emin": 1118000, "pcf": 45},
}

# NDS Table 4A size factor for Fb, by nominal width (depth) and thickness
_CF_2_3 = {4: 1.5, 5: 1.4, 6: 1.3, 8: 1.2, 10: 1.1, 12: 1.0, 14: 0.9, 16: 0.9}
_CF_4 = {4: 1.5, 5: 1.4, 6: 1.3, 8: 1.3, 10: 1.2, 12: 1.1, 14: 1.0, 16: 1.0}
DRESSED = {2: 1.5, 3: 2.5, 4: 3.5, 6: 5.5, 8: 7.25, 10: 9.25, 12: 11.25, 14: 13.25, 16: 15.25}
DRESSED_TIMBER = {6: 5.5, 8: 7.5, 10: 9.5, 12: 11.5, 14: 13.5, 16: 15.5, 18: 17.5, 20: 19.5, 24: 23.5}
GLULAM_WIDTHS = [3.125, 5.125, 6.75, 8.75]
LVL_DEPTHS = [9.25, 11.25, 11.875, 14, 16, 18, 20, 24]
PSL_DEPTHS = [9.25, 11.25, 11.875, 14, 16, 18]
DENSITY = 35.0   # pcf, DF-L / glulam (G = 0.50) for self weight


def _frac(x):
    from .common import frac
    return frac(x)


# ---------------------------------------------------------------- catalog
def catalog(kinds=None):
    """All candidate members as dicts: name, kind, b, d, grade, reference values."""
    out = []
    kinds = set(kinds or ("sawn", "timber", "glulam", "lvl", "psl"))
    if "sawn" in kinds:
        for g in ("DF-L No.2", "DF-L No.1"):
            for nom in (8, 10, 12, 14):
                for plies in (1, 2, 3, 4):
                    b, d = 1.5 * plies, DRESSED[nom]
                    out.append({"kind": "sawn", "name": f"{'(' + str(plies) + ') ' if plies > 1 else ''}2x{nom} {g}",
                                "b": b, "d": d, "grade": g, "ref": SAWN[g], "CF": _CF_2_3[nom], "plies": plies})
            for nom in (8, 10, 12, 14, 16):
                out.append({"kind": "sawn", "name": f"4x{nom} {g}", "b": 3.5, "d": DRESSED[nom], "grade": g,
                            "ref": SAWN[g], "CF": _CF_4[nom], "plies": 1})
    if "timber" in kinds:
        for g in ("DF-L No.1 B&S",):
            for wnom, dnoms in ((6, (10, 12, 14, 16, 18)), (8, (12, 14, 16, 18, 20)), (10, (14, 16, 18, 20, 24))):
                for dn in dnoms:
                    b, d = DRESSED_TIMBER[wnom], DRESSED_TIMBER[dn]
                    CF = (12 / d) ** (1 / 9) if d > 12 else 1.0
                    out.append({"kind": "timber", "name": f"{wnom}x{dn} {g}", "b": b, "d": d, "grade": g,
                                "ref": TIMBER[g], "CF": CF, "plies": 1})
    if "glulam" in kinds:
        for g in ("24F-V4 DF", "24F-V8 DF"):
            for b in GLULAM_WIDTHS:
                for n in range(4, 41):
                    d = 1.5 * n
                    if d < 1.5 * b or d > 6.5 * b + 6:
                        continue
                    out.append({"kind": "glulam", "name": f"{_frac(b)} × {_frac(d)} {g} GLB", "b": b, "d": d,
                                "grade": g, "ref": GLULAM[g], "CF": 1.0, "plies": 1})
    if "lvl" in kinds:
        for plies in (1, 2, 3, 4):
            for d in LVL_DEPTHS:
                b = 1.75 * plies
                out.append({"kind": "lvl", "name": f"{'(' + str(plies) + ') ' if plies > 1 else ''}1-3/4 × {_frac(d)} 2.0E LVL",
                            "b": b, "d": d, "grade": "2.0E LVL", "ref": SCL["2.0E LVL"], "plies": plies})
    if "psl" in kinds:
        for b in (3.5, 5.25, 7.0):
            for d in PSL_DEPTHS:
                out.append({"kind": "psl", "name": f"{_frac(b)} × {_frac(d)} 2.2E PSL", "b": b, "d": d,
                            "grade": "2.2E PSL", "ref": SCL["2.2E PSL"], "plies": 1})
    for c in out:
        pcf = c["ref"].get("pcf", DENSITY)
        c["plf"] = pcf * c["b"] * c["d"] / 144
    return out


KIND_LABEL = {"sawn": "Sawn lumber", "timber": "Timber", "glulam": "Glulam", "lvl": "LVL", "psl": "PSL"}


# ---------------------------------------------------------------- analysis (once per beam)
class _Proxy:
    """Stand-in section for the steel FE model: unit I, given self weight."""

    def __init__(self, plf):
        self.Ix = self.Iy = 1.0
        self.W = plf
        self.name = "wood"


class Analysis:
    """FE results for the beam's loads (no self weight) plus a unit 1 klf self-weight case."""

    def __init__(self, model: dict):
        m = steel_beam.normalize(model)
        st = m["settings"]
        st["shear_deformation"] = False
        st["axis"] = "x"
        m0 = dict(m, self_weight=False)
        self.m = m
        self.fe = steel_beam._FE(m0, _Proxy(0.0))
        # same load positions (zero magnitude) so both meshes have identical nodes
        ms = dict(m, self_weight=True,
                  dist_loads=[dict(d, w1=0.0, w2=0.0) for d in m["dist_loads"]],
                  point_loads=[dict(p, P=0.0, M=0.0) for p in m["point_loads"]])
        self.fe_sw = steel_beam._FE(ms, _Proxy(1000.0))           # 1 klf dead
        if not np.allclose(self.fe.x, self.fe_sw.x):
            raise DesignError("Internal error: self-weight mesh does not match the load mesh.")
        self.sw_on = bool(m["self_weight"])
        present = set(self.fe.types_present) | ({"D"} if self.sw_on else set())
        if not present:
            raise DesignError("No loads on the beam.")
        combos = service_combos(present, st, gravity_wind_only=False)
        self.W, self.labels = self.fe.expand(combos)
        keys = self.fe.case_keys
        self.cd = np.array([max(CD.get(t, 1.0) for t, f in lb["factors"].items() if f != 0) for lb in self.labels])
        self.fD = np.array([lb["factors"].get("D", 0.0) for lb in self.labels])
        fe, fs = self.fe, self.fe_sw
        sw_idx = fs.case_keys.index(("D", None)) if ("D", None) in fs.case_keys else None

        def comb(A0, A1):       # A0: cases × n, A1: cases × n (self weight)
            out = self.W @ A0 if len(keys) else np.zeros((len(self.labels), A1.shape[1]))
            sw = A1[sw_idx] if sw_idx is not None else np.zeros(A1.shape[1])
            return out, np.outer(self.fD, sw) if self.sw_on else np.zeros_like(out)

        self.M0, self.Msw = comb(np.concatenate([fe.Mi, fe.Mj], axis=1), np.concatenate([fs.Mi, fs.Mj], axis=1))
        self.V0, self.Vsw = comb(np.concatenate([fe.Vi, fe.Vj], axis=1), np.concatenate([fs.Vi, fs.Vj], axis=1))
        self.D0, self.Dsw = comb(fe.defl, fs.defl)
        R0 = fe.R[[2 * i for i in fe.sup_nodes]]                    # supports × cases
        Rs = fs.R[[2 * i for i in fs.sup_nodes]]
        self.R0, self.Rsw = comb(R0.T, Rs.T)
        # live-only and total-service rows for deflection
        self.live_rows = [i for i, lb in enumerate(self.labels) if set(lb["factors"]) <= {"L", "Lr", "S", "R"}]
        self.x = fe.x / 12
        self.bounds, self.cant = fe.bounds, fe.span_cant
        # separate transient-only analysis for live deflection
        from .combos import transient_combos
        tc = transient_combos(set(self.fe.types_present), st)
        self.Wt, self.lt = self.fe.expand(tc) if tc else (np.zeros((0, len(keys))), [])
        self.Dt = self.Wt @ fe.defl if len(self.lt) else np.zeros((0, len(fe.x)))
        # dead-only deflection for creep
        dead = [{"name": "D", "ref": "", "factors": {"D": 1.0}}]
        Wd, ld = self.fe.expand(dead) if "D" in self.fe.types_present else (np.zeros((0, len(keys))), [])
        self.Dd0 = (Wd @ fe.defl)[0] if len(ld) else np.zeros(len(fe.x))
        self.Ddsw = fs.defl[sw_idx] if sw_idx is not None else np.zeros(len(fe.x))
        self.span_len = [b - a for a, b in zip(self.bounds, self.bounds[1:])]
        # unbraced lengths for beam stability (top edge: positive moment, bottom: negative)
        self.lu = {}
        for fl in ("top", "bottom"):
            pts = steel_beam._brace_points(m, fl)
            if pts is None:
                self.lu[fl] = 0.0
            else:   # free ends of cantilevers are unbraced: include both beam ends
                pts = steel_beam._unique_sorted([0.0, m["length"]] + list(pts))
                self.lu[fl] = max(b - a for a, b in zip(pts, pts[1:]))
        self.has_neg = None

    # ------------------------------------------------------------ per member
    def _diagrams(self, M, V, target=240):
        """ASD moment (kip-ft) and shear (kip) envelopes along the beam."""
        ne = M.shape[1] // 2
        step = max(1, ne // target)
        idx = sorted(set(list(range(0, ne, step)) + [ne - 1]))
        xi, xj = self.x[:-1], self.x[1:]
        x, out = [], {"M_max": [], "M_min": [], "V_max": [], "V_min": []}
        for e in idx:
            for xv, col in ((xi[e], e), (xj[e], ne + e)):
                x.append(round(float(xv), 4))
                out["M_max"].append(round(float(M[:, col].max()) / 12000, 3))
                out["M_min"].append(round(float(M[:, col].min()) / 12000, 3))
                out["V_max"].append(round(float(V[:, col].max()) / 1000, 3))
                out["V_min"].append(round(float(V[:, col].min()) / 1000, 3))
        return {"x": x, **out}

    def check(self, mem: dict, wet=False, Ct=1.0, kcr=None, diagrams=False) -> dict:
        b, d, ref, kind = mem["b"], mem["d"], mem["ref"], mem["kind"]
        st = self.m["settings"]
        if wet and kind in ("lvl", "psl"):
            raise DesignError("Structural composite lumber is not rated for wet service.")
        A, S, I = b * d, b * d * d / 6, b * d ** 3 / 12
        w_sw = mem["plf"] / 1000.0
        M = self.M0 * 1000 + self.Msw * w_sw * 1000              # lb-in
        V = (self.V0 + self.Vsw * w_sw) * 1000                   # lb
        Mpos = np.maximum(M.max(axis=1), 0)
        Mneg = np.maximum(-M.min(axis=1), 0)
        Vmax = np.abs(V).max(axis=1)
        # adjustment factors
        if kind == "timber":      # NDS Supplement Table 4D wet service factors
            CM = {"Fb": 1.0, "Fv": 1.0, "Fc_perp": 0.67, "E": 1.0} if wet else {"Fb": 1, "Fv": 1, "Fc_perp": 1, "E": 1}
        elif kind == "sawn":
            CM = {"Fb": 0.85 if ref["Fb"] * mem["CF"] > 1150 else 1.0, "Fv": 0.97, "Fc_perp": 0.67, "E": 0.9} if wet \
                else {"Fb": 1, "Fv": 1, "Fc_perp": 1, "E": 1}
        elif kind == "glulam":
            CM = {"Fb": 0.8, "Fv": 0.875, "Fc_perp": 0.53, "E": 0.833} if wet else {"Fb": 1, "Fv": 1, "Fc_perp": 1, "E": 1}
        else:
            CM = {"Fb": 1, "Fv": 1, "Fc_perp": 1, "E": 1}
        Ep = ref["E"] * CM["E"] * Ct
        Emin_p = ref["Emin"] * CM["E"] * Ct
        if kind in ("lvl", "psl"):
            CF = (12 / d) ** ref["size_exp"]
        else:
            CF = mem.get("CF", 1.0)
        Lspan = max(self.span_len)

        def CL_for(lu, Fb_star):
            if lu <= 0:
                return 1.0, 0.0
            r = lu * 12 / d
            Le = 2.06 * lu * 12 if r < 7 else (1.63 * lu * 12 + 3 * d if r <= 14.3 else 1.84 * lu * 12)
            RB = math.sqrt(Le * d / b ** 2)
            if RB > 50:
                return 0.0, RB
            FbE = 1.20 * Emin_p / RB ** 2
            a = FbE / Fb_star
            return (1 + a) / 1.9 - math.sqrt(((1 + a) / 1.9) ** 2 - a / 0.95), RB

        rows = []
        worst = {"bending": None, "shear": None}
        for i, cd in enumerate(self.cd):
            for sign, Mi in (("+", Mpos[i]), ("−", Mneg[i])):
                if Mi <= 1e-9:
                    continue
                lu = self.lu["top"] if sign == "+" else self.lu["bottom"]
                if kind == "glulam":
                    Fb = ref["Fb_pos"] if sign == "+" else ref["Fb_neg"]
                    Fb_star = Fb * cd * CM["Fb"] * Ct
                    CV = min(1.0, (5.125 / b) ** 0.1 * (12 / d) ** 0.1 * (21 / Lspan) ** 0.1)
                    CL, RB = CL_for(lu, Fb_star)
                    adj = min(CL, CV)
                    Fbp = Fb_star * adj
                    fac = f"CD {cd:g} · CM {CM['Fb']:g} · min(CL {CL:.3f}, CV {CV:.3f})"
                else:
                    Fb = ref["Fb"]
                    Fb_star = Fb * cd * CM["Fb"] * Ct * CF
                    CL, RB = CL_for(lu, Fb_star)
                    Fbp = Fb_star * CL
                    fac = f"CD {cd:g} · CM {CM['Fb']:g} · CF {CF:.3f} · CL {CL:.3f}"
                if RB > 50:
                    raise DesignError(f"{mem['name']}: slenderness RB > 50 (NDS 3.3.3.7); brace the compression edge.")
                fb = Mi / S
                r = fb / Fbp if Fbp > 0 else 99.0
                if worst["bending"] is None or r > worst["bending"]["ratio"]:
                    worst["bending"] = {"ratio": r, "fb": fb, "Fbp": Fbp, "M": Mi / 12000, "combo": steel_beam._label(self.labels[i]),
                                        "sign": sign, "factors": fac, "lu": lu, "Fb": Fb}
            Fvp = ref["Fv"] * cd * CM["Fv"] * Ct
            fv = 1.5 * Vmax[i] / A
            r = fv / Fvp
            if worst["shear"] is None or r > worst["shear"]["ratio"]:
                worst["shear"] = {"ratio": r, "fv": fv, "Fvp": Fvp, "V": Vmax[i] / 1000, "combo": steel_beam._label(self.labels[i]),
                                  "factors": f"CD {cd:g} · CM {CM['Fv']:g}"}
        # deflection (fe used E = 29000 ksi, I = 1 in^4)
        scale = E_STEEL * 1000 / (Ep * I)                         # ksi→psi
        D_all = (self.D0 + self.Dsw * w_sw) * scale
        D_live = self.Dt * scale

        def span_check(Drows, labels, limit):
            best = None
            for k, (a, b2) in enumerate(zip(self.bounds, self.bounds[1:])):
                sel = (self.x >= a - 1e-6) & (self.x <= b2 + 1e-6)
                Ls = (b2 - a) * 12 * (2 if self.cant[k] else 1)
                allow = Ls / limit
                for j in range(len(Drows)):
                    dv = float(np.abs(Drows[j][sel]).max())
                    r = dv / allow
                    if best is None or r > best["ratio"]:
                        best = {"ratio": r, "defl": dv, "allow": allow, "span": k + 1,
                                "combo": steel_beam._label(labels[j]) if labels else ""}
            return best

        tot_rows = [i for i, lb in enumerate(self.labels) if all(f >= 0 for f in lb["factors"].values())
                    and set(lb["factors"]) <= {"D", "L", "Lr", "S", "R"}]
        d_tl = span_check(D_all[tot_rows], [self.labels[i] for i in tot_rows], st["defl_limit_TL"]) if tot_rows else None
        d_ll = span_check(D_live, self.lt, st["defl_limit_LL"]) if len(self.lt) else None
        Kcr = kcr or (2.0 if wet else 1.5)
        creep = float(np.abs((self.Dd0 + self.Ddsw * w_sw * self.sw_on) * scale).max()) * (Kcr - 1)
        # bearing
        Rmax = np.maximum((self.R0 + self.Rsw * w_sw) * 1000, 0).max(axis=0)   # lb per support
        Fcp = ref["Fc_perp"] * CM["Fc_perp"] * Ct
        brg_len = st["bearing_support"]
        lb_req = Rmax / (b * Fcp)
        checks = [
            _chk(f"Bending ({worst['bending']['sign']}M, {worst['bending']['combo']})", worst["bending"]["fb"], worst["bending"]["Fbp"], "psi", "NDS 3.3") if worst["bending"] else None,
            _chk(f"Shear ({worst['shear']['combo']})", worst["shear"]["fv"], worst["shear"]["Fvp"], "psi", "NDS 3.4"),
            _chk(f"Live deflection (L/{st['defl_limit_LL']:g})", d_ll["defl"], d_ll["allow"], "in", "IBC 1604.3") if d_ll else None,
            _chk(f"Total deflection (L/{st['defl_limit_TL']:g})", d_tl["defl"], d_tl["allow"], "in", "IBC 1604.3") if d_tl else None,
            _chk(f"Bearing length at supports (Fc⊥' = {Fcp:.0f} psi)", float(lb_req.max()), brg_len, "in", "NDS 3.10"),
        ]
        checks = [c for c in checks if c]
        ok = all(c["ok"] for c in checks)
        return {
            "name": mem["name"], "kind": mem["kind"], "kind_label": KIND_LABEL[mem["kind"]], "b": b, "d": d,
            "grade": mem["grade"], "plf": mem["plf"], "ok": bool(ok), "max_ratio": round(max(c["dcr"] for c in checks), 3),
            "checks": checks, "bending": worst["bending"], "shear": worst["shear"], "defl_LL": d_ll, "defl_TL": d_tl,
            "creep_extra": creep, "Kcr": Kcr, "reactions_lb": [float(r) for r in Rmax], "bearing_req": [float(v) for v in lb_req],
            "props": {"A": A, "S": S, "I": I, "E": ref["E"], "Emin": ref["Emin"], "Fb": ref.get("Fb", ref.get("Fb_pos")),
                      "Fv": ref["Fv"], "Fc_perp": ref["Fc_perp"], "CF": CF, "Ep": Ep, "Emin_p": Emin_p},
            "governing": max(checks, key=lambda c: c["dcr"])["name"],
            "length": self.m["length"],
            "diagrams": self._diagrams(M, V) if diagrams else None,
        }


def _chk(name, demand, capacity, unit, ref):
    r = demand / capacity if capacity > 0 else 99.0
    return {"name": name, "demand": round(float(demand), 4), "capacity": round(float(capacity), 4), "unit": unit,
            "dcr": round(float(r), 4), "ok": bool(r <= 1.0 + 1e-9), "ref": ref, "note": ""}


GRADES = {"sawn": SAWN, "timber": TIMBER, "glulam": GLULAM, "lvl": {"2.0E LVL": SCL["2.0E LVL"]}, "psl": {"2.2E PSL": SCL["2.2E PSL"]}}


def member_from_spec(member: dict) -> dict:
    """A catalog member by name, or a custom rectangular member {kind, grade, b, d, plies}."""
    name = member.get("name")
    if name and not member.get("custom"):
        mem = next((c for c in catalog() if c["name"] == name), None)
        if mem is None:
            raise DesignError(f"Unknown wood member '{name}'.")
        return mem
    kind = member.get("kind") or "sawn"
    if kind not in GRADES:
        raise DesignError(f"Unknown wood product '{kind}'.")
    grade = member.get("grade") or next(iter(GRADES[kind]))
    if grade not in GRADES[kind]:
        raise DesignError(f"Grade '{grade}' is not available for this product.")
    try:
        b, d = float(member.get("b")), float(member.get("d"))
        plies = int(member.get("plies") or 1)
    except (TypeError, ValueError):
        raise DesignError("Custom wood member needs numeric width b and depth d (in).")
    if not (0.75 <= b <= 24 and 1.5 <= d <= 72) or not 1 <= plies <= 6:
        raise DesignError("Custom wood member: b 0.75–24 in, d 1.5–72 in, 1–6 plies.")
    ref = GRADES[kind][grade]
    bt = b * plies
    if kind == "sawn":
        nom = min(_CF_2_3, key=lambda n: abs(DRESSED.get(n, n - 0.75) - d))
        CF = (_CF_4 if b >= 3.5 else _CF_2_3)[nom]
    elif kind == "timber":
        CF = (12 / d) ** (1 / 9) if d > 12 else 1.0
    else:
        CF = 1.0
    mem = {"kind": kind, "name": f"{'(' + str(plies) + ') ' if plies > 1 else ''}{_frac(b)} × {_frac(d)} {grade}",
           "b": bt, "d": d, "grade": grade, "ref": ref, "CF": CF, "plies": plies}
    mem["plf"] = ref.get("pcf", DENSITY) * bt * d / 144
    return mem


def alternatives(model: dict, kinds=None, wet=False, max_depth=None, per_kind=2) -> dict:
    """Lightest passing wood members of each kind for a steel beam model."""
    an = Analysis(model)
    found = {}
    for mem in sorted(catalog(kinds), key=lambda c: (c["plf"], c["d"])):
        if max_depth and mem["d"] > float(max_depth) + 1e-9:
            continue
        lst = found.setdefault(mem["kind"], [])
        if len(lst) >= per_kind or any(abs(o["b"] - mem["b"]) < 1e-6 and abs(o["d"] - mem["d"]) < 1e-6 for o in lst):
            continue
        try:
            r = an.check(mem, wet=wet)
        except DesignError:
            continue
        if r["ok"]:
            lst.append({k: r[k] for k in ("name", "kind", "kind_label", "b", "d", "grade", "plf", "max_ratio", "governing")})
    order = ["sawn", "timber", "glulam", "lvl", "psl"]
    return {"options": [o for k in order for o in found.get(k, [])],
            "note": "ASD per NDS with ASCE 7-22 2.4 combinations; CD from the shortest-duration load in each combination."}


def check_member(model: dict, member: dict, wet=False) -> dict:
    """Full check of one wood member (by catalog name, or custom b, d, grade, kind)."""
    an = Analysis(model)
    mem = member_from_spec(member)
    r = an.check(mem, wet=wet, diagrams=True)
    r["notes"] = [
        "ASD: ASCE 7-22 Section 2.4 combinations; load duration factor CD from the shortest-duration load in each combination (NDS 2.3.2).",
        "Dry service, normal temperature (CM = Ct = 1.0) unless wet service is selected. Incising and flat-use factors are 1.0.",
        "Shear checked at the maximum shear (NDS 3.4.3.1 permits shear at d from the support for uniform loads).",
        f"Long-term creep (Kcr = {r['Kcr']}) adds {r['creep_extra']:.2f} in of deflection under dead load (NDS 3.5.2).",
        "Repetitive member factor Cr not applied." if mem["kind"] == "sawn" and mem["plies"] > 1 else None,
        "Generic SCL design values; confirm with the product's evaluation report." if mem["kind"] in ("lvl", "psl") else None,
        "Multi-ply members must be fastened together per the manufacturer or NDS so the plies share load." if mem.get("plies", 1) > 1 else None,
    ]
    r["notes"] = [n for n in r["notes"] if n]
    r["combos"] = len(an.labels)
    return r
