"""Cantilevered or top-restrained retaining wall on a spread footing with toe, heel and
optional shear key. Stem: reinforced concrete (ACI 318-19) or reinforced CMU (TMS 402
strength design). All values are per foot of wall.

Stability (overturning, sliding, bearing) uses service loads per IBC 1807.2.3: 1.0 × nominal
loads with 0.7E (and 0.6W, wind entered at strength level). Strength design of the stem and
footing uses ASCE 7-22 2.3 combinations with 1.6H.

Units: ft, in, lb, psf, pcf, psi at the interface; results in lb/ft, ft-lb/ft, psf for
stability and kip/ft, kip-ft/ft for member strength.

Coordinates: x from the toe edge of the footing toward the heel; y up from the top of the
footing. Earth pressure for stability acts on the vertical plane through the back of the heel.

model = {
  "mode": "cantilever" | "restrained",      # restrained: stem propped at support_height
  "base_fixity": "fixed" | "pinned",        # restrained only
  "slab_restraint": False,                  # a slab on grade at the base resists sliding
  "support_height": 9.0,                    # ft above the top of footing (default: top of stem)
  "H": 8.0,                                 # retained height, top of footing to backfill at the stem (ft)
  "ext_height": 0, "ext_type": "stem" | "fence", "wind_psf": 0,    # wall/fence above the backfill
  "stem_material": "concrete" | "cmu",
  "t_top": 8, "t_bot": 12, "batter": "front" | "back",             # concrete stem (in)
  "fc": 3000, "fy": 60000, "fc_ftg": 3000,                         # psi
  "cmu_t": 8 | 10 | 12, "fm": 2000, "grout": "solid" | "partial", "cmu_d": None (centred),
  "stem_bar": "#5", "stem_spacing": 12, "stem_cover": 2,           # soil-face bars
  "front_bar": "", "front_spacing": 12,                            # optional front-face bars (concrete)
  "stem_sections": [{"height": 4, "bar": "#5", "spacing": 24}],    # bars above a height (curtailment)
  "toe": 2, "heel": 3.5, "footing_t": 14,                          # ft, ft, in
  "toe_bar": "#5", "toe_spacing": 12, "heel_bar": "#5", "heel_spacing": 12, "cover_bot": 3, "cover_top": 2,
  "key_depth": 0, "key_width": 12, "key_x": None,                  # in, in, ft from the toe edge
  "toe_soil": 1.0, "use_toe_soil": True,                           # soil over the toe (ft)
  "beta": 0, "gamma": 120,                                         # backfill slope (deg), soil unit weight (pcf)
  "pressure": "efp" | "rankine" | "coulomb", "efp": 35, "phi": 34, "delta": 0, "efp_rest": 55,
  "use_pv": True,                                                  # count the vertical component of active pressure
  "passive": 250, "passive_neglect": 12, "q_allow": 2000, "mu": 0.35,
  "surcharge": 0, "surcharge_type": "L" | "D",                     # psf over the heel/backfill
  "adj_type": "none" | "line" | "strip", "adj_load": 0, "adj_dist": 0, "adj_width": 0,
  "axial_D": 0, "axial_L": 0, "axial_e": 0,                        # plf on the stem; e (in) + toward the toe
  "seismic": "none" | "kae" | "pcf" | "mo", "dkae": 0, "seis_pcf": 0, "kh": 0, "seis_r": 0.6, "seis_h_factor": 1.6,
  "fs_ot": 1.5, "fs_sl": 1.5, "fs_seis": 1.1, "bearing_increase": 1.33, "middle_third": False,
  "heel_upward": False, "gamma_c": 150
}
"""
from __future__ import annotations

import math

from .common import DesignError, num, check, limit, summarize, Steps

BARS = {3: (0.375, 0.11), 4: (0.5, 0.20), 5: (0.625, 0.31), 6: (0.75, 0.44), 7: (0.875, 0.60),
        8: (1.0, 0.79), 9: (1.128, 1.00), 10: (1.27, 1.27), 11: (1.41, 1.56)}
ES = 29.0e6                    # psi
CMU_ACTUAL = {8: 7.625, 10: 9.625, 12: 11.625}
CMU_HOLLOW = {8: 39.0, 10: 47.0, 12: 54.0}      # psf, 125 pcf units (ASCE 7 Table C3.1-1, approx.)
CMU_SOLID = {8: 81.0, 10: 102.0, 12: 123.0}
CMU_SHELL = 1.25               # in, face shell thickness
TYPES = ("D", "L", "H", "W", "E")
_PROP_CACHE = {}               # prop reactions of fixed-base stems, keyed by the loads


# ----------------------------------------------------------------------------- earth pressure
def rankine_ka(phi, beta=0.0):
    """Rankine active coefficient for a backfill sloping at beta (degrees). The thrust acts
    parallel to the slope."""
    p, b = math.radians(phi), math.radians(beta)
    if beta > phi + 1e-9:
        raise DesignError("The backfill slope cannot be steeper than the friction angle φ.")
    r = math.sqrt(max(math.cos(b) ** 2 - math.cos(p) ** 2, 0.0))
    return math.cos(b) * (math.cos(b) - r) / (math.cos(b) + r)


def coulomb_ka(phi, delta=0.0, beta=0.0, alpha=0.0):
    """Coulomb active coefficient. alpha: batter of the wall back from vertical (degrees).
    The thrust acts at delta to the normal of the back face."""
    p, d, b, a = (math.radians(v) for v in (phi, delta, beta, alpha))
    if beta > phi + 1e-9:
        raise DesignError("The backfill slope cannot be steeper than the friction angle φ.")
    root = math.sqrt(max(math.sin(p + d) * math.sin(p - b), 0.0) / (math.cos(a + d) * math.cos(a - b)))
    return math.cos(p - a) ** 2 / (math.cos(a) ** 2 * math.cos(a + d) * (1 + root) ** 2)


def mononobe_okabe_kae(phi, kh, delta=0.0, beta=0.0, kv=0.0, alpha=0.0):
    """Mononobe-Okabe total (static + seismic) active coefficient."""
    th = math.atan(kh / (1 - kv))
    p, d, b, a = (math.radians(v) for v in (phi, delta, beta, alpha))
    if p - th - b < -1e-9:
        raise DesignError("Mononobe-Okabe has no solution: φ − θ − β < 0 (kh too large for this slope and φ).")
    root = math.sqrt(max(math.sin(p + d) * math.sin(p - th - b), 0.0) / (math.cos(d + a + th) * math.cos(b - a)))
    return math.cos(p - th - a) ** 2 / (math.cos(th) * math.cos(a) ** 2 * math.cos(d + a + th) * (1 + root) ** 2)


def at_rest_k0(phi, beta=0.0):
    """Jaky at-rest coefficient, increased for a sloping backfill: (1 − sin φ)(1 + sin β)."""
    return (1 - math.sin(math.radians(phi))) * (1 + math.sin(math.radians(beta)))


# ----------------------------------------------------------------------------- section strength
def conc_flexure(As, d, fc, fy, b=12.0):
    """φMn (kip-ft) of a singly reinforced rectangular section, ACI 318-19 22.2, 21.2.2."""
    if As <= 0 or d <= 0:
        return {"phiMn": 0.0, "Mn": 0.0, "phi": 0.9, "a": 0.0, "c": 0.0, "eps_t": 0.0}
    a = As * fy / (0.85 * fc * b)
    beta1 = min(0.85, max(0.65, 0.85 - 0.05 * (fc - 4000) / 1000))
    c = a / beta1
    eps_t = 0.003 * (d - c) / c
    eps_ty = fy / ES
    if eps_t >= eps_ty + 0.003:
        phi = 0.9
    elif eps_t <= eps_ty:
        phi = 0.65
    else:
        phi = 0.65 + 0.25 * (eps_t - eps_ty) / 0.003
    Mn = max(As * fy * (d - a / 2), 0.0) / 12000
    return {"phiMn": phi * Mn, "Mn": Mn, "phi": phi, "a": a, "c": c, "eps_t": eps_t}


def conc_shear(As, d, fc, b=12.0, size_effect=True):
    """φVc (kip) without shear reinforcement, ACI 318-19 Table 22.5.5.1(c):
    Vc = 8 λs λ ρw^(1/3) √f'c bw d ≤ 5 λ √f'c bw d, λ = 1."""
    if d <= 0:
        return {"phiVc": 0.0, "lam_s": 1.0, "rho": 0.0}
    rho = max(As, 0.0) / (b * d)
    lam_s = min(1.0, math.sqrt(2 / (1 + d / 10))) if size_effect else 1.0
    Vc = min(8 * lam_s * rho ** (1 / 3) * math.sqrt(fc) * b * d, 5 * math.sqrt(fc) * b * d)
    return {"phiVc": 0.75 * Vc / 1000, "lam_s": lam_s, "rho": rho}


def cmu_flexure(As, d, fm, fy, b=12.0):
    """φMn (kip-ft) of reinforced masonry, TMS 402 9.3.2 (0.80 f'm stress block), φ = 0.90."""
    if As <= 0 or d <= 0:
        return {"phiMn": 0.0, "Mn": 0.0, "phi": 0.9, "a": 0.0}
    a = As * fy / (0.80 * fm * b)
    Mn = max(As * fy * (d - a / 2), 0.0) / 12000
    return {"phiMn": 0.9 * Mn, "Mn": Mn, "phi": 0.9, "a": a}


def cmu_shear(Mu, Vu, dv, Anv, fm, partial=False):
    """φVn (kip) of masonry without shear reinforcement, TMS 402 9.3.4.1.2:
    Vnm = [4.0 − 1.75(Mu/Vu dv)] Anv √f'm (axial load neglected), upper limit per Eq. 9-18/9-19,
    γg = 0.75 for partially grouted walls, φ = 0.80. Mu in kip-ft, Vu in kip."""
    r = 1.0 if Vu <= 1e-9 else min(1.0, abs(Mu) * 12 / (abs(Vu) * dv))
    vnm = (4.0 - 1.75 * r) * Anv * math.sqrt(fm)
    cap = (6.0 if r <= 0.25 else 4.0 if r >= 1.0 else 6.0 - 2.0 * (r - 0.25) / 0.75) * Anv * math.sqrt(fm)
    gg = 0.75 if partial else 1.0
    return {"phiVn": 0.8 * gg * min(vnm, cap) / 1000, "ratio": r, "gamma_g": gg}


def ld_straight(db, fc, fy, top=False):
    """Tension development length (in), ACI 318-19 Table 25.4.2.3 (clear spacing ≥ 2db and
    cover ≥ db, uncoated bars, normalweight concrete)."""
    psi_t = 1.3 if top else 1.0
    psi_g = 1.0 if fy <= 60000 else 1.15 if fy <= 80000 else 1.3
    k = 25.0 if db <= 0.75 + 1e-9 else 20.0
    return max(fy * psi_t * psi_g / (k * math.sqrt(min(fc, 10000))) * db, 12.0)


def ldh_hook(db, fc, fy, spacing):
    """Standard hook development length (in), ACI 318-19 25.4.3.1 with ψo = 1.0 (side cover
    ≥ 6db along the wall) and ψr = 1.0 when the bar spacing ≥ 6db, else 1.6."""
    psi_r = 1.0 if spacing >= 6 * db - 1e-9 else 1.6
    psi_c = fc / 15000 + 0.6 if fc < 6000 else 1.0
    return max(fy * psi_r * psi_c / (55 * math.sqrt(min(fc, 10000))) * db ** 1.5, 8 * db, 6.0)


def cmu_lap(db, fm, fy, t_actual, spacing):
    """Masonry development/lap length (in), TMS 402 Eq. 6-1: ld = 0.13 db² fy γ / (K √f'm) ≥ 12 in."""
    gam = 1.0 if db <= 0.625 + 1e-9 else 1.3 if db <= 0.875 + 1e-9 else 1.5
    K = max(min((t_actual - db) / 2, spacing - db, 9 * db), 1e-6)
    return max(0.13 * db ** 2 * fy * gam / (K * math.sqrt(fm)), 12.0)


# ----------------------------------------------------------------------------- helpers
def _bar(v, label, allow_none=False):
    s = str(v or "").strip().lstrip("#")
    if not s or s.lower() == "none":
        if allow_none:
            return None
        raise DesignError(f"{label}: choose a bar size.")
    try:
        n = int(float(s))
    except ValueError:
        raise DesignError(f"{label}: '{v}' is not a bar size (use #3 to #11).")
    if n not in BARS:
        raise DesignError(f"{label}: use a bar size from #3 to #11.")
    return n


def _poly(pts):
    """Area and centroid x of a polygon [(x, y), ...]."""
    A = cx = 0.0
    for i, (x1, y1) in enumerate(pts):
        x2, y2 = pts[(i + 1) % len(pts)]
        cr = x1 * y2 - x2 * y1
        A += cr
        cx += (x1 + x2) * cr
    A /= 2
    if abs(A) < 1e-12:
        return 0.0, 0.0
    return abs(A), cx / (6 * A)


class _StemLoads:
    """Lateral loads on the stem by load type. Positive pressure pushes toward the toe;
    positive moment puts the soil face in tension."""

    def __init__(self):
        self.pieces = []      # (y1, y2, p1, p2, type, label)   psf, linear between y1 and y2
        self.moments = []     # (y, M, type)                    ft-lb/ft applied at y

    def add(self, y1, y2, p1, p2, typ, label):
        if y2 - y1 > 1e-9 and (abs(p1) > 1e-12 or abs(p2) > 1e-12):
            self.pieces.append((y1, y2, p1, p2, typ, label))

    def cantilever(self, y, typ):
        """Shear and moment at height y from the loads of one type above y (free top)."""
        V = M = 0.0
        for a, b, pa, pb, t, _ in self.pieces:
            if t != typ or b <= y:
                continue
            lo = max(a, y)
            pl = pa + (pb - pa) * (lo - a) / (b - a)
            L = b - lo
            F = (pl + pb) / 2 * L
            Mlo = L * L * (pl + 2 * pb) / 6          # first moment about lo
            V += F
            M += Mlo + F * (lo - y)
        for ym, M0, t in self.moments:
            if t == typ and ym >= y - 1e-9:
                M += M0
        return V, M

    def resultant(self, typ=None, label=None):
        """Total force and its height above the stem base."""
        F = Mb = 0.0
        for a, b, pa, pb, t, lb in self.pieces:
            if (typ and t != typ) or (label and lb != label):
                continue
            f = (pa + pb) / 2 * (b - a)
            F += f
            Mb += (b - a) ** 2 * (pa + 2 * pb) / 6 + f * a
        return F, (Mb / F if abs(F) > 1e-12 else 0.0)

    def top_reaction(self, typ, hs, fixity):
        """Reaction of a prop at height hs. fixity 'pinned': statics. 'fixed': compatibility
        of a propped cantilever with uniform EI, R = 3∫Mc(y)(hs − y)dy / hs³."""
        if not any(pc[4] == typ for pc in self.pieces) and not any(mm[2] == typ for mm in self.moments):
            return 0.0
        if fixity == "pinned":
            return self.cantilever(0.0, typ)[1] / hs
        key = (tuple(pc[:5] for pc in self.pieces if pc[4] == typ), tuple(mm for mm in self.moments if mm[2] == typ), hs)
        if key in _PROP_CACHE:
            return _PROP_CACHE[key]
        n = 200
        s = 0.0
        for i in range(n + 1):
            y = hs * i / n
            w = 1 if i in (0, n) else 4 if i % 2 else 2
            s += w * self.cantilever(y, typ)[1] * (hs - y)
        if len(_PROP_CACHE) > 500:
            _PROP_CACHE.clear()
        _PROP_CACHE[key] = R = 3 * (s * hs / n / 3) / hs ** 3
        return R


def _bearing(V, Mnet, B):
    """Soil pressure under a rigid strip of width B for a vertical resultant V at x̄ = Mnet/V
    from the toe. No tension: partial contact when the resultant is outside the middle third."""
    if V <= 0:
        return {"ok": False, "q_toe": 0.0, "q_heel": 0.0, "q_max": float("inf"), "e": 0.0, "xbar": 0.0,
                "contact": 0.0, "kern": False, "seg": (0.0, 0.0, 0.0, 0.0)}
    xbar = Mnet / V
    e = B / 2 - xbar
    if xbar <= 1e-6 or xbar >= B - 1e-6:
        return {"ok": False, "q_toe": 0.0, "q_heel": 0.0, "q_max": float("inf"), "e": e, "xbar": xbar,
                "contact": 0.0, "kern": False, "seg": (0.0, 0.0, 0.0, 0.0)}
    if abs(e) <= B / 6 + 1e-12:
        qt, qh = V / B * (1 + 6 * e / B), V / B * (1 - 6 * e / B)
        seg, Lc, kern = (0.0, B, qt, qh), B, True
    elif e > 0:
        Lc = 3 * xbar
        qt, qh = 2 * V / Lc, 0.0
        seg, kern = (0.0, Lc, qt, 0.0), False
    else:
        Lc = 3 * (B - xbar)
        qt, qh = 0.0, 2 * V / Lc
        seg, kern = (B - Lc, B, 0.0, qh), False
    return {"ok": True, "q_toe": qt, "q_heel": qh, "q_max": max(qt, qh), "e": e, "xbar": xbar,
            "contact": Lc, "kern": kern, "seg": seg}


def _seg_force(seg, a, b, about):
    """Force of the linear pressure segment (x0, x1, q0, q1) between a and b and its moment
    about x = about (positive lever arm = |x − about|)."""
    x0, x1, q0, q1 = seg
    lo, hi = max(a, x0), min(b, x1)
    if hi - lo <= 1e-12 or x1 - x0 <= 1e-12:
        return 0.0, 0.0
    s = (q1 - q0) / (x1 - x0)
    ql, qh = q0 + s * (lo - x0), q0 + s * (hi - x0)
    L = hi - lo
    F = (ql + qh) / 2 * L
    xc = lo + (L * (ql + 2 * qh) / (3 * (ql + qh)) if abs(ql + qh) > 1e-12 else L / 2)
    return F, F * abs(xc - about)


def _combine(items, f):
    V = MR = Hh = MOT = 0.0
    for it in items:
        k = f.get(it["type"], 0.0)
        if not k:
            continue
        if it["kind"] == "V":
            V += k * it["F"]
            MR += k * it["F"] * it["arm"]
        else:
            Hh += k * it["F"]
            MOT += k * it["F"] * it["arm"]
    return V, MR, Hh, MOT


def _label(f, order=("D", "H", "L", "W", "E")):
    out = []
    for t in order:
        k = f.get(t, 0.0)
        if k:
            out.append(t if abs(k - 1) < 1e-9 else f"{k:g}{t}")
    return " + ".join(out)


# ----------------------------------------------------------------------------- input
def normalize(model: dict) -> dict:
    m = model or {}
    p = {"name": m.get("name") or ""}
    p["mode"] = "restrained" if str(m.get("mode") or "cantilever").startswith("restr") else "cantilever"
    p["fixity"] = "pinned" if str(m.get("base_fixity") or "fixed") == "pinned" else "fixed"
    p["slab"] = bool(m.get("slab_restraint", False))
    p["H"] = num(m.get("H"), "Retained height", 1, 40, default=8)
    p["ext"] = num(m.get("ext_height"), "Height above the backfill", 0, 20, default=0)
    p["ext_type"] = "fence" if str(m.get("ext_type") or "stem") == "fence" else "stem"
    p["wind"] = num(m.get("wind_psf"), "Wind pressure", 0, 200, default=0)
    p["hstem"] = p["H"] + (p["ext"] if p["ext_type"] == "stem" else 0.0)
    p["material"] = "cmu" if str(m.get("stem_material") or "concrete").lower() in ("cmu", "masonry") else "concrete"
    p["fy"] = num(m.get("fy"), "fy", 40000, 100000, default=60000)
    p["fc"] = num(m.get("fc"), "Stem f'c", 2500, 10000, default=3000)
    p["fc_ftg"] = num(m.get("fc_ftg"), "Footing f'c", 2500, 10000, default=p["fc"])
    p["gamma_c"] = num(m.get("gamma_c"), "Concrete unit weight", 90, 160, default=150)
    if p["material"] == "cmu":
        tn = int(num(m.get("cmu_t"), "CMU thickness", 8, 12, default=8))
        if tn not in CMU_ACTUAL:
            raise DesignError("CMU nominal thickness must be 8, 10 or 12 in.")
        p["cmu_t"] = tn
        p["t_top"] = p["t_bot"] = CMU_ACTUAL[tn]
        p["fm"] = num(m.get("fm"), "f'm", 1500, 4000, default=2000)
        p["grout"] = "partial" if str(m.get("grout") or "solid") == "partial" else "solid"
        p["batter"] = "front"
    else:
        p["t_bot"] = num(m.get("t_bot"), "Stem thickness at the base", 6, 60, default=12)
        p["t_top"] = num(m.get("t_top"), "Stem thickness at the top", 6, 60, default=p["t_bot"])
        if p["t_top"] > p["t_bot"] + 1e-9:
            raise DesignError("The stem cannot be thicker at the top than at the base.")
        p["batter"] = "back" if str(m.get("batter") or "front") == "back" else "front"
    p["stem_bar"] = _bar(m.get("stem_bar") or "#5", "Stem bars")
    p["stem_sp"] = num(m.get("stem_spacing"), "Stem bar spacing", 2, 72, default=16 if p["material"] == "cmu" else 12)
    p["stem_cover"] = num(m.get("stem_cover"), "Stem cover", 0.75, 6, default=2)
    p["front_bar"] = _bar(m.get("front_bar"), "Front-face bars", allow_none=True) if p["material"] == "concrete" else None
    p["front_sp"] = num(m.get("front_spacing"), "Front-face bar spacing", 2, 72, default=12)
    if p["material"] == "cmu":
        t = p["t_bot"]
        d = m.get("cmu_d")
        p["cmu_d"] = num(d, "CMU bar depth d", 1.5, t - 1.5) if d not in (None, "", 0) else t / 2
        if p["stem_sp"] % 8 > 1e-6:
            raise DesignError("CMU bar spacing must be a multiple of 8 in (cell module).")
    secs = []
    for i, r in enumerate(m.get("stem_sections") or []):
        if not isinstance(r, dict) or r.get("height") in (None, ""):
            continue
        y = num(r.get("height"), f"Stem section {i + 1} height", 0, p["hstem"])
        if y <= 1e-9 or y >= p["hstem"] - 1e-9:
            raise DesignError(f"Stem section {i + 1}: the height must be between the base and the top of the stem.")
        b = _bar(r.get("bar") or p["stem_bar"], f"Stem section {i + 1} bars")
        s = num(r.get("spacing"), f"Stem section {i + 1} spacing", 2, 96, default=p["stem_sp"])
        if p["material"] == "cmu" and s % 8 > 1e-6:
            raise DesignError(f"Stem section {i + 1}: CMU bar spacing must be a multiple of 8 in.")
        secs.append({"y": y, "bar": b, "sp": s})
    p["sections"] = sorted(secs, key=lambda r: r["y"])
    hs = m.get("support_height")
    p["hs"] = num(hs, "Support height", 1, p["hstem"]) if hs not in (None, "", 0) else p["hstem"]

    p["toe"] = num(m.get("toe"), "Toe length", 0, 30, default=2)
    p["heel"] = num(m.get("heel"), "Heel length", 0, 40, default=3.5)
    p["tf"] = num(m.get("footing_t"), "Footing thickness", 8, 72, default=14)
    p["B"] = p["toe"] + p["t_bot"] / 12 + p["heel"]
    p["toe_bar"] = _bar(m.get("toe_bar") or "#5", "Toe bars")
    p["toe_sp"] = num(m.get("toe_spacing"), "Toe bar spacing", 2, 36, default=12)
    p["heel_bar"] = _bar(m.get("heel_bar") or "#5", "Heel bars")
    p["heel_sp"] = num(m.get("heel_spacing"), "Heel bar spacing", 2, 36, default=12)
    p["cover_bot"] = num(m.get("cover_bot"), "Footing bottom cover", 1.5, 6, default=3)
    p["cover_top"] = num(m.get("cover_top"), "Footing top cover", 1.5, 6, default=2)
    p["key_d"] = num(m.get("key_depth"), "Key depth", 0, 72, default=0)
    p["key_w"] = num(m.get("key_width"), "Key width", 6, 48, default=12)
    kx = m.get("key_x")
    p["key_x"] = num(kx, "Key location", 0, p["B"]) if kx not in (None, "") else p["toe"]
    if p["key_d"] > 0 and p["key_x"] + p["key_w"] / 12 > p["B"] + 1e-6:
        p["key_x"] = max(p["B"] - p["key_w"] / 12, 0.0)
    p["toe_soil"] = num(m.get("toe_soil"), "Soil over the toe", 0, 20, default=0)
    p["use_toe_soil"] = bool(m.get("use_toe_soil", True))

    p["beta"] = num(m.get("beta"), "Backfill slope", 0, 45, default=0)
    p["gamma"] = num(m.get("gamma"), "Soil unit weight", 60, 160, default=120)
    meth = str(m.get("pressure") or "efp").lower()
    if meth not in ("efp", "rankine", "coulomb"):
        raise DesignError("Lateral pressure method must be efp, rankine or coulomb.")
    p["method"] = meth
    p["efp"] = num(m.get("efp"), "Active equivalent fluid pressure", 5, 200, default=35)
    p["efp_rest"] = num(m.get("efp_rest"), "At-rest equivalent fluid pressure", 5, 250, default=55)
    p["phi"] = num(m.get("phi"), "Friction angle φ", 15, 50, default=34)
    p["delta"] = num(m.get("delta"), "Wall friction δ", 0, 40, default=0)
    if p["delta"] > p["phi"]:
        raise DesignError("Wall friction δ cannot exceed φ.")
    p["use_pv"] = bool(m.get("use_pv", True))
    p["pp"] = num(m.get("passive"), "Passive pressure", 0, 1500, default=250)
    p["pp_neglect"] = num(m.get("passive_neglect"), "Passive depth neglected", 0, 120, default=12)
    p["q_allow"] = num(m.get("q_allow"), "Allowable bearing", 300, 50000, default=2000)
    p["mu"] = num(m.get("mu"), "Friction coefficient", 0, 1, default=0.35)
    p["q"] = num(m.get("surcharge"), "Surcharge", 0, 5000, default=0)
    p["q_type"] = "D" if str(m.get("surcharge_type") or "L").upper() == "D" else "L"
    at = str(m.get("adj_type") or "none").lower()
    p["adj_type"] = at if at in ("line", "strip") else "none"
    p["adj_load"] = num(m.get("adj_load"), "Adjacent load", 0, 1e6, default=0)
    p["adj_dist"] = num(m.get("adj_dist"), "Adjacent load distance", 0, 200, default=0)
    p["adj_width"] = num(m.get("adj_width"), "Strip width", 0, 200, default=0)
    if p["adj_type"] == "strip" and p["adj_load"] > 0 and p["adj_width"] <= 0:
        raise DesignError("Give the width of the strip load.")
    p["PD"] = num(m.get("axial_D"), "Axial dead load", 0, 1e6, default=0)
    p["PL"] = num(m.get("axial_L"), "Axial live load", 0, 1e6, default=0)
    p["ecc"] = num(m.get("axial_e"), "Axial load eccentricity", -24, 24, default=0)
    sm = str(m.get("seismic") or "none").lower()
    p["seismic"] = sm if sm in ("kae", "pcf", "mo") else "none"
    p["dkae"] = num(m.get("dkae"), "ΔKae", 0, 2, default=0)
    p["seis_pcf"] = num(m.get("seis_pcf"), "Seismic increment", 0, 200, default=0)
    p["kh"] = num(m.get("kh"), "kh", 0, 0.8, default=0)
    p["seis_r"] = num(m.get("seis_r"), "Height of the seismic resultant (ratio of H)", 1 / 3, 2 / 3, default=0.6)
    p["seis_hf"] = num(m.get("seis_h_factor"), "H load factor with seismic", 1.0, 1.6, default=1.6)
    p["fs_ot"] = num(m.get("fs_ot"), "Overturning safety factor", 1, 5, default=1.5)
    p["fs_sl"] = num(m.get("fs_sl"), "Sliding safety factor", 1, 5, default=1.5)
    p["fs_seis"] = num(m.get("fs_seis"), "Seismic safety factor", 1, 5, default=1.1)
    p["brg_inc"] = num(m.get("bearing_increase"), "Bearing increase for wind/seismic", 1, 2, default=1.33)
    p["middle_third"] = bool(m.get("middle_third", False))
    p["heel_upward"] = bool(m.get("heel_upward", False))
    w = m.get("stem_weight_psf")
    p["stem_psf"] = num(w, "Stem weight", 10, 400) if w not in (None, "", 0) else None
    return p


def _thick(p, y):
    """Stem thickness (in) at height y."""
    y = min(max(y, 0.0), p["hstem"])
    return p["t_bot"] + (p["t_top"] - p["t_bot"]) * y / p["hstem"]


def _geometry(p):
    tb, tt = p["t_bot"] / 12, p["t_top"] / 12
    xf_bot, xb_bot = p["toe"], p["toe"] + tb
    if p["batter"] == "back":
        xf_top, xb_top = xf_bot, xf_bot + tt
    else:
        xb_top, xf_top = xb_bot, xb_bot - tt
    xb_H = xb_bot + (xb_top - xb_bot) * p["H"] / p["hstem"]          # back face at the backfill level
    rise = (p["B"] - xb_H) * math.tan(math.radians(p["beta"]))
    return {"B": p["B"], "toe": p["toe"], "heel": p["heel"], "tf": p["tf"] / 12, "H": p["H"], "hstem": p["hstem"],
            "ext": p["ext"], "ext_type": p["ext_type"], "t_top": p["t_top"], "t_bot": p["t_bot"],
            "xf_bot": xf_bot, "xb_bot": xb_bot, "xf_top": xf_top, "xb_top": xb_top, "xb_H": xb_H,
            "rise": rise, "Ha": p["H"] + rise + p["tf"] / 12, "beta": p["beta"],
            "key_d": p["key_d"] / 12, "key_w": p["key_w"] / 12, "key_x": p["key_x"],
            "toe_soil": p["toe_soil"] if p["use_toe_soil"] else 0.0, "hs": p["hs"]}


def _coefficients(p):
    """Horizontal and vertical lateral pressure coefficients, and the seismic increment."""
    g = p["gamma"]
    c = {"Ka": None}
    if p["mode"] == "restrained":
        if p["method"] == "efp":
            c.update(Kh=p["efp_rest"] / g, Kv=0.0, desc=f"at-rest equivalent fluid pressure {p['efp_rest']:g} pcf")
        else:
            k0 = at_rest_k0(p["phi"], p["beta"])
            c.update(Kh=k0, Kv=0.0, Ka=k0, desc="at-rest K0 = (1 − sin φ)(1 + sin β)")
    elif p["method"] == "efp":
        c.update(Kh=p["efp"] / g, Kv=0.0, desc=f"equivalent fluid pressure {p['efp']:g} pcf (horizontal)")
    elif p["method"] == "rankine":
        ka = rankine_ka(p["phi"], p["beta"])
        b = math.radians(p["beta"])
        c.update(Ka=ka, Kh=ka * math.cos(b), Kv=ka * math.sin(b), desc="Rankine, thrust parallel to the backfill slope")
    else:
        ka = coulomb_ka(p["phi"], p["delta"], p["beta"])
        d = math.radians(p["delta"])
        c.update(Ka=ka, Kh=ka * math.cos(d), Kv=ka * math.sin(d), desc="Coulomb, thrust at δ to the horizontal")
    if not p["use_pv"]:
        c["Kv"] = 0.0
    dk = 0.0
    if p["seismic"] == "kae":
        dk = p["dkae"]
    elif p["seismic"] == "pcf":
        dk = p["seis_pcf"] / g
    elif p["seismic"] == "mo" and p["kh"] > 0:
        kae = mononobe_okabe_kae(p["phi"], p["kh"], p["delta"], p["beta"])
        ka0 = coulomb_ka(p["phi"], p["delta"], p["beta"])
        dk = max(kae - ka0, 0.0) * math.cos(math.radians(p["delta"]))
        c.update(Kae=kae, Ka_coulomb=ka0)
    c["dKh"] = dk
    return c


def _adjacent(p, n=24):
    """Lateral pressure on the stem from a line or strip load behind the wall (elastic
    solution doubled for a rigid wall). Returns [(y1, y2, p1, p2)] over the retained height."""
    H, Q, a = p["H"], p["adj_load"], p["adj_dist"]
    if p["adj_type"] == "none" or Q <= 0:
        return []

    def sig(z):
        if z <= 1e-9:
            return 0.0
        if p["adj_type"] == "line":
            mm, nn = a / H, z / H
            if mm <= 0.4:
                return Q / H * 0.20 * nn / (0.16 + nn ** 2) ** 2
            return Q / H * 1.28 * mm ** 2 * nn / (mm ** 2 + nn ** 2) ** 2
        t1, t2 = math.atan(a / z), math.atan((a + p["adj_width"]) / z)
        bb, al = t2 - t1, (t1 + t2) / 2
        return 2 * Q / math.pi * (bb - math.sin(bb) * math.cos(2 * al))

    out = []
    for i in range(n):
        y1, y2 = H * i / n, H * (i + 1) / n
        out.append((y1, y2, sig(H - y1), sig(H - y2)))
    return out


def _loads(p, g, c):
    """Stem lateral loads and the list of forces on the wall + footing free body."""
    gam, H, Ha, B, tf = p["gamma"], p["H"], g["Ha"], p["B"], g["tf"]
    Kh, Kv, dKh = c["Kh"], c["Kv"], c["dKh"]
    sl = _StemLoads()
    sl.add(0, H, Kh * gam * H, 0.0, "H", "earth")
    if p["q"] > 0:
        sl.add(0, H, Kh * p["q"], Kh * p["q"], "H", "surcharge")
    for y1, y2, p1, p2 in _adjacent(p):
        sl.add(y1, y2, p1, p2, "H", "adjacent")
    if p["wind"] > 0 and p["ext"] > 0:
        sl.add(H, H + p["ext"], p["wind"], p["wind"], "W", "wind")
    r = p["seis_r"]
    if dKh > 0:
        P = 0.5 * dKh * gam * H ** 2
        sl.add(0, H, P / H * (4 - 6 * r), P / H * (6 * r - 2), "E", "seismic")
    e = p["ecc"] / 12
    if p["PD"] and e:
        sl.moments.append((p["hstem"], p["PD"] * e, "D"))
    if p["PL"] and e:
        sl.moments.append((p["hstem"], p["PL"] * e, "L"))

    items = []

    def add(name, kind, typ, F, arm):
        if abs(F) > 1e-9:
            items.append({"name": name, "kind": kind, "type": typ, "F": F, "arm": arm})

    # weights
    if p["material"] == "cmu":
        tn = p["cmu_t"]
        if p["stem_psf"]:
            psf = p["stem_psf"]
        elif p["grout"] == "solid":
            psf = CMU_SOLID[tn]
        else:
            psf = CMU_HOLLOW[tn] + (CMU_SOLID[tn] - CMU_HOLLOW[tn]) * min(1.0, 8.0 / p["stem_sp"])
        p["stem_psf_used"] = psf
        add("Stem (CMU)", "V", "D", psf * p["hstem"], g["xf_bot"] + p["t_bot"] / 24)
    else:
        A, cx = _poly([(g["xf_bot"], 0), (g["xb_bot"], 0), (g["xb_top"], p["hstem"]), (g["xf_top"], p["hstem"])])
        w = p["stem_psf"] * p["hstem"] if p["stem_psf"] else p["gamma_c"] * A
        add("Stem", "V", "D", w, cx)
    add("Footing", "V", "D", p["gamma_c"] * B * tf, B / 2)
    if p["key_d"] > 0:
        add("Shear key", "V", "D", p["gamma_c"] * g["key_d"] * g["key_w"], g["key_x"] + g["key_w"] / 2)
    A, cx = _poly([(g["xb_bot"], 0), (B, 0), (B, H), (g["xb_H"], H)])
    add("Soil over heel", "V", "D", gam * A, cx)
    base = B - g["xb_H"]
    if g["rise"] > 0:
        add("Sloping backfill wedge", "V", "D", gam * 0.5 * base * g["rise"], B - base / 3)
    if p["use_toe_soil"] and p["toe_soil"] > 0 and p["toe"] > 0:
        add("Soil over toe", "V", "D", gam * p["toe_soil"] * p["toe"], p["toe"] / 2)
    if p["q"] > 0 and base > 0:
        add(f"Surcharge over heel ({p['q_type']})", "V", p["q_type"], p["q"] * base, B - base / 2)
    xP = (g["xf_top"] + g["xb_top"]) / 2 - e
    add("Axial dead load on stem", "V", "D", p["PD"], xP)
    add("Axial live load on stem", "V", "L", p["PL"], xP)
    # lateral loads on the vertical plane through the heel
    add("Vertical component of earth pressure", "V", "H", 0.5 * Kv * gam * Ha ** 2 + Kv * p["q"] * Ha, B)
    name = "At-rest earth pressure" if p["mode"] == "restrained" else "Active earth pressure"
    add(name, "H", "H", 0.5 * Kh * gam * Ha ** 2, Ha / 3)
    add("Surcharge (lateral)", "H", "H", Kh * p["q"] * Ha, Ha / 2)
    Fa, ya = sl.resultant(label="adjacent")
    add("Adjacent load (lateral)", "H", "H", Fa, ya + tf)
    if p["wind"] > 0 and p["ext"] > 0:
        add("Wind above backfill", "H", "W", p["wind"] * p["ext"], tf + H + p["ext"] / 2)
    add("Seismic earth pressure increment", "H", "E", 0.5 * dKh * gam * Ha ** 2, r * Ha)
    # top restraint
    R = {}
    if p["mode"] == "restrained":
        for t in TYPES:
            R[t] = sl.top_reaction(t, p["hs"], p["fixity"])
            add(f"Top restraint reaction ({t})", "H", t, -R[t], p["hs"] + tf)
    return sl, items, R


def _passive(p):
    """Service passive resistance in front of the toe, footing and key (lb/ft)."""
    surf = p["toe_soil"] if p["use_toe_soil"] else 0.0
    z1 = p["pp_neglect"] / 12
    z2 = surf + p["tf"] / 12 + p["key_d"] / 12
    if p["pp"] <= 0 or z2 <= z1:
        return {"Pp": 0.0, "z1": z1, "z2": z2, "surf": surf}
    return {"Pp": 0.5 * p["pp"] * (z2 ** 2 - z1 ** 2), "z1": z1, "z2": z2, "surf": surf}


def _service_cases(p, items):
    has = {t: any(it["type"] == t for it in items) for t in TYPES}
    cs = [{"D": 1, "H": 1}]
    if has["L"]:
        cs.append({"D": 1, "H": 1, "L": 1})
    if has["W"]:
        cs.append({"D": 1, "H": 1, "W": 0.6})
        if has["L"]:
            cs.append({"D": 1, "H": 1, "L": 0.75, "W": 0.45})
    if has["E"]:
        cs.append({"D": 1, "H": 1, "E": 0.7})
        if has["L"]:
            cs.append({"D": 1, "H": 1, "L": 0.75, "E": 0.525})
    return cs


def _strength_combos(p, items, sl):
    has = {t: any(it["type"] == t for it in items) or any(pc[4] == t for pc in sl.pieces)
           or any(mm[2] == t for mm in sl.moments) for t in TYPES}
    cs = [{"D": 1.4, "H": 1.6}, {"D": 1.2, "L": 1.6, "H": 1.6}, {"D": 0.9, "H": 1.6}]
    if not has["L"]:
        cs[1] = {"D": 1.2, "H": 1.6}
    if has["W"]:
        cs += [{"D": 1.2, "L": 1.0, "W": 1.0, "H": 1.6}, {"D": 0.9, "W": 1.0, "H": 1.6}]
    if has["E"]:
        hf = p["seis_hf"]
        cs += [{"D": 1.2, "L": 1.0, "E": 1.0, "H": hf}, {"D": 0.9, "E": 1.0, "H": hf}]
    for c in cs:
        if not has["L"]:
            c.pop("L", None)
    return cs


def _stability(p, g, items):
    """Overturning, sliding and bearing for each service case."""
    B = p["B"]
    pas = _passive(p)
    out = []
    for f in _service_cases(p, items):
        V, MR, Hh, MOT = _combine(items, f)
        seis = bool(f.get("E"))
        trans = seis or bool(f.get("W"))
        fs_o_req = p["fs_seis"] if seis else p["fs_ot"]
        fs_s_req = p["fs_seis"] if seis else p["fs_sl"]
        fs_ot = MR / MOT if MOT > 1e-9 else 99.0
        fric = p["mu"] * max(V, 0.0)
        resist = fric + pas["Pp"]
        fs_sl = 99.0 if p["slab"] or Hh <= 1e-9 else resist / Hh
        b = _bearing(V, MR - MOT, B)
        qa = p["q_allow"] * (p["brg_inc"] if trans else 1.0)
        out.append({"name": _label(f), "factors": f, "seismic": seis, "V": V, "H": Hh, "MR": MR, "MOT": MOT,
                    "fs_ot": min(fs_ot, 99.0), "fs_ot_req": fs_o_req, "fs_sl": min(fs_sl, 99.0), "fs_sl_req": fs_s_req,
                    "friction": fric, "passive": pas["Pp"], "resist": resist,
                    "q_toe": b["q_toe"], "q_heel": b["q_heel"], "q_max": b["q_max"], "q_allow": qa,
                    "e": b["e"], "xbar": b["xbar"], "contact": b["contact"], "kern": b["kern"], "stable": b["ok"],
                    "seg": b["seg"]})
    return out, pas


# ----------------------------------------------------------------------------- stem
def _stem_steel(p, y, face="soil"):
    """Bars resisting tension on the given face at height y: (bar no., spacing, d, As per ft)."""
    t = _thick(p, y)
    bar, sp = p["stem_bar"], p["stem_sp"]
    for s in p["sections"]:
        if y >= s["y"] - 1e-9:
            bar, sp = s["bar"], s["sp"]
    db = BARS[bar][0]
    if p["material"] == "cmu":
        d = p["cmu_d"] if face == "soil" else t - p["cmu_d"]
    elif face == "soil":
        d = t - p["stem_cover"] - db / 2
    elif p["front_bar"]:
        bar, sp = p["front_bar"], p["front_sp"]
        db = BARS[bar][0]
        d = t - p["stem_cover"] - db / 2
    else:                       # single layer near the soil face working in the other direction
        d = p["stem_cover"] + db / 2
    return bar, sp, d, BARS[bar][1] * 12 / sp, t


def _stem_capacity(p, y, face, Mu, Vu):
    bar, sp, d, As, t = _stem_steel(p, y, face)
    out = {"y": y, "t": t, "d": d, "As": As, "bar": bar, "sp": sp, "face": face}
    if p["material"] == "cmu":
        beff = 12 * min(sp, 6 * p["cmu_t"], 72) / sp               # TMS 402 5.1.2
        fl = cmu_flexure(As, d, p["fm"], p["fy"], beff)
        partial = p["grout"] == "partial"
        bw = 12 * min(8.0, sp) / sp if partial else 12.0
        sh = cmu_shear(Mu, Vu, t, bw * d, p["fm"], partial)
        eps_y = p["fy"] / ES
        As_max = 0.64 * p["fm"] * beff * d * (0.0025 / (0.0025 + 1.5 * eps_y)) / p["fy"]
        out.update(phiMn=fl["phiMn"], phiVn=sh["phiVn"], a=fl["a"], phi=0.9, beff=beff, As_max=As_max,
                   shear_ratio=sh["ratio"], Anv=bw * d)
    else:
        fl = conc_flexure(As, d, p["fc"], p["fy"])
        sh = conc_shear(As, d, p["fc"])
        out.update(phiMn=fl["phiMn"], phiVn=sh["phiVc"], a=fl["a"], phi=fl["phi"], eps_t=fl["eps_t"],
                   lam_s=sh["lam_s"], rho=sh["rho"])
    return out


def _stem(p, sl, R, combos):
    """Factored shear and moment envelopes along the stem and the section checks."""
    hs = p["hs"]
    restrained = p["mode"] == "restrained"

    def vm(y, t):
        V, M = sl.cantilever(y, t)
        if restrained and y < hs - 1e-9:
            V -= R[t]
            M -= R[t] * (hs - y)
        return V, M

    types = [t for t in TYPES if any(pc[4] == t for pc in sl.pieces) or any(mm[2] == t for mm in sl.moments)]

    def factored(y):
        base = {t: vm(y, t) for t in types}
        res = []
        for f in combos:
            V = sum(f.get(t, 0) * base[t][0] for t in types)
            M = sum(f.get(t, 0) * base[t][1] for t in types)
            res.append((V, M, f))
        return res

    def env(y):
        res = factored(y)
        mp = max(res, key=lambda r: r[1])
        mn = min(res, key=lambda r: r[1])
        v = max(res, key=lambda r: abs(r[0]))
        return {"y": y, "Mpos": max(mp[1], 0.0) / 1000, "Mpos_combo": mp[2], "Mneg": min(mn[1], 0.0) / 1000,
                "Mneg_combo": mn[2], "V": abs(v[0]) / 1000, "V_combo": v[2]}

    n = 60
    ys = [p["hstem"] * i / n for i in range(n + 1)]
    if restrained:
        ys = sorted(set(ys + [max(hs - 1e-6, 0.0)]))
    grid = [env(y) for y in ys]
    sections = []

    def section(y, label, face="soil"):
        e = env(y)
        Mu = e["Mpos"] if face == "soil" else -e["Mneg"]
        cap = _stem_capacity(p, y, face, Mu, e["V"])
        order = ("D", "L", "W", "E", "H")
        cap.update(label=label, Mu=Mu, Vu=e["V"], M_combo=_label(e["Mpos_combo"] if face == "soil" else e["Mneg_combo"], order),
                   V_combo=_label(e["V_combo"], order))
        sections.append(cap)
        return cap

    section(0.0, "base")
    for s in p["sections"]:
        section(s["y"], f"{s['y']:g} ft above footing")
    span = None
    if restrained:
        worst = min(grid, key=lambda e: e["Mneg"])
        if worst["Mneg"] < -1e-6:
            span = section(worst["y"], f"span, {worst['y']:.2f} ft above footing", face="front")
        top = section(max(hs - 1e-6, 0.0), "top support", face="front")
        top["label"] = "top support"
    return {"grid": grid, "sections": sections, "span": span}


# ----------------------------------------------------------------------------- footing
def _heel_down(p, g, f):
    """Factored downward load on the heel: force (lb/ft) and moment about the back face of the stem."""
    heel, H, gam = p["heel"], p["H"], p["gamma"]
    tanb = math.tan(math.radians(p["beta"]))
    fD, fL, fH = f.get("D", 0), f.get("L", 0), f.get("H", 0)
    wf = p["gamma_c"] * p["tf"] / 12
    h0 = H + (g["xb_bot"] - g["xb_H"]) * tanb                 # soil height at the stem face
    V = fD * (wf * heel + gam * h0 * heel + gam * 0.5 * heel ** 2 * tanb)
    M = fD * (wf * heel ** 2 / 2 + gam * h0 * heel ** 2 / 2 + gam * 0.5 * heel ** 2 * tanb * heel * 2 / 3)
    fq = fD if p["q_type"] == "D" else fL
    V += fq * p["q"] * heel
    M += fq * p["q"] * heel ** 2 / 2
    return V, M


def _footing(p, g, c, items, combos, cases, pas):
    """Factored toe and heel moments/shears and the key demand."""
    B, toe, heel = p["B"], p["toe"], p["heel"]
    wf = p["gamma_c"] * p["tf"] / 12
    fcf, fy = p["fc_ftg"], p["fy"]
    dbt, Abt = BARS[p["toe_bar"]]
    dbh, Abh = BARS[p["heel_bar"]]
    d_toe = p["tf"] - p["cover_bot"] - dbt / 2
    d_heel = p["tf"] - p["cover_top"] - dbh / 2
    As_toe, As_heel = Abt * 12 / p["toe_sp"], Abh * 12 / p["heel_sp"]
    Pv = next((it["F"] for it in items if it["name"].startswith("Vertical component")), 0.0)

    # factored soil pressure for each combination that is in equilibrium on the base
    dists, skipped = [], []
    for f in combos:
        V, MR, Hh, MOT = _combine(items, f)
        b = _bearing(V, MR - MOT, B)
        name = _label(f, ("D", "L", "W", "E", "H"))
        if b["ok"]:
            dists.append({"name": name, "f": f, "seg": b["seg"], "fD": f.get("D", 0), "q_max": b["q_max"], "real": True})
        else:
            skipped.append(name)
    gov = max((cs for cs in cases if cs["stable"]), key=lambda cs: cs["q_max"] / cs["q_allow"], default=None)
    if gov:
        x0, x1, q0, q1 = gov["seg"]
        dists.append({"name": f"1.6 × service pressure ({gov['name']})", "f": None, "seg": (x0, x1, 1.6 * q0, 1.6 * q1),
                      "fD": 0.9, "q_max": 1.6 * gov["q_max"], "real": False})
    out = {"d_toe": d_toe, "d_heel": d_heel, "As_toe": As_toe, "As_heel": As_heel, "skipped": skipped,
           "toe": None, "heel": None, "heel_up": None, "key": None}
    if toe > 1e-6 and dists:
        dv = d_toe / 12
        best_m = best_v = None
        for ds in dists:
            Fm, Mm = _seg_force(ds["seg"], 0, toe, toe)
            Mu = Mm - ds["fD"] * wf * toe ** 2 / 2
            xs = max(toe - dv, 0.0)
            Fv, _ = _seg_force(ds["seg"], 0, xs, xs)
            Vu = Fv - ds["fD"] * wf * xs
            if best_m is None or Mu > best_m[0]:
                best_m = (Mu, ds["name"], ds["q_max"])
            if best_v is None or Vu > best_v[0]:
                best_v = (Vu, ds["name"])
        fl = conc_flexure(As_toe, d_toe, fcf, fy)
        sh = conc_shear(As_toe, d_toe, fcf, size_effect=False)
        out["toe"] = {"Mu": max(best_m[0], 0) / 1000, "M_combo": best_m[1], "qu_max": best_m[2],
                      "Vu": max(best_v[0], 0) / 1000, "V_combo": best_v[1], "phiMn": fl["phiMn"], "phi": fl["phi"],
                      "phiVn": sh["phiVc"], "d": d_toe, "As": As_toe, "a": fl["a"]}
    if heel > 1e-6:
        best_m = best_v = up = None
        for ds in dists:
            if not ds["real"]:
                continue
            f = ds["f"]
            Vd, Md = _heel_down(p, g, f)
            Vd += f.get("H", 0) * Pv
            Md += f.get("H", 0) * Pv * heel
            Fu, Mu_up = _seg_force(ds["seg"], g["xb_bot"], B, g["xb_bot"])
            Vn, Mn = Vd - Fu, Md - Mu_up                      # net of the upward soil pressure
            V1, M1 = (Vn, Mn) if p["heel_upward"] else (Vd, Md)
            if best_m is None or M1 > best_m[0]:
                best_m = (M1, ds["name"])
            if best_v is None or V1 > best_v[0]:
                best_v = (V1, ds["name"])
            if up is None or Mn < up[0]:
                up = (Mn, ds["name"], Vn)
        if best_m is None:                                   # no combination in equilibrium: downward loads only
            for f in combos:
                Vd, Md = _heel_down(p, g, f)
                Vd += f.get("H", 0) * Pv
                Md += f.get("H", 0) * Pv * heel
                nm = _label(f, ("D", "L", "W", "E", "H"))
                if best_m is None or Md > best_m[0]:
                    best_m = (Md, nm)
                if best_v is None or Vd > best_v[0]:
                    best_v = (Vd, nm)
        fl = conc_flexure(As_heel, d_heel, fcf, fy)
        sh = conc_shear(As_heel, d_heel, fcf, size_effect=False)
        out["heel"] = {"Mu": max(best_m[0], 0) / 1000, "M_combo": best_m[1], "Vu": max(best_v[0], 0) / 1000,
                       "V_combo": best_v[1], "phiMn": fl["phiMn"], "phi": fl["phi"], "phiVn": sh["phiVc"],
                       "d": d_heel, "As": As_heel, "a": fl["a"], "upward": p["heel_upward"]}
        if up and up[0] < -1.0:
            flb = conc_flexure(As_toe, d_toe, fcf, fy)
            shb = conc_shear(As_toe, d_toe, fcf, size_effect=False)
            out["heel_up"] = {"Mu": -up[0] / 1000, "M_combo": up[1], "Vu": max(-up[2], 0) / 1000,
                              "phiMn": flb["phiMn"], "phiVn": shb["phiVc"]}
    if p["key_d"] > 0 and pas["Pp"] > 0:
        z2 = pas["z2"]
        za = max(z2 - p["key_d"] / 12, pas["z1"])
        Pk = 0.5 * p["pp"] * (z2 ** 2 - za ** 2)
        Mk = p["pp"] * ((z2 ** 3 - za ** 3) / 3 - (z2 - p["key_d"] / 12) * (z2 ** 2 - za ** 2) / 2)
        hk = p["key_w"] - 2.0                                 # ACI 318-19 14.5.1.7, cast against soil
        S = 12 * hk ** 2 / 6
        out["key"] = {"Vu": 1.6 * Pk / 1000, "Mu": 1.6 * Mk / 1000,
                      "phiMn": 0.6 * 5 * math.sqrt(fcf) * S / 12000,
                      "phiVn": 0.6 * (4 / 3) * math.sqrt(fcf) * 12 * hk / 1000, "h_eff": hk}
    return out


def _development(name, bar, spacing, avail, res, fc, fy, top):
    """Development of footing bars from the stem face to the end of the toe or heel: straight
    (ld reduced for excess steel, 25.4.10.1) or, where that does not fit, a standard hook."""
    db = BARS[bar][0]
    ld = ld_straight(db, fc, fy, top=top)
    need = max(ld * min(1.0, res["Mu"] / res["phiMn"] if res["phiMn"] > 0 else 1.0), 12.0)
    if avail >= need - 1e-9:
        return limit(f"{name} bar development beyond the stem face", avail, need, ref="ACI 318-19 25.4.2.3, 25.4.10.1",
                     unit="in", kind="min", note=f"straight bars: ld = {ld:.1f} in × As,req/As,prov ≥ 12 in")
    ldh = ldh_hook(db, fc, fy, spacing)
    return limit(f"{name} bar development beyond the stem face (hooked)", avail, ldh, ref="ACI 318-19 25.4.3.1",
                 unit="in", kind="min", note=f"straight development needs {need:.1f} in: provide standard hooks at the end, ldh = {ldh:.1f} in")


# ----------------------------------------------------------------------------- analysis
def _quick(p):
    """Stability only: worst demand/capacity ratios over the service cases (used by design)."""
    g = _geometry(p)
    c = _coefficients(p)
    sl, items, R = _loads(p, g, c)
    cases, pas = _stability(p, g, items)
    ot = max(cs["fs_ot_req"] / max(cs["fs_ot"], 1e-9) for cs in cases)
    sld = max(cs["fs_sl_req"] / max(cs["fs_sl"], 1e-9) for cs in cases)
    brg = max((cs["q_max"] / cs["q_allow"]) if cs["stable"] else 99.0 for cs in cases)
    kern = all(cs["kern"] for cs in cases)
    return ot, sld, brg, kern


def analyze(model: dict) -> dict:
    p = normalize(model)
    g = _geometry(p)
    c = _coefficients(p)
    sl, items, R = _loads(p, g, c)
    cases, pas = _stability(p, g, items)
    combos = _strength_combos(p, items, sl)
    stem = _stem(p, sl, R, combos)
    ftg = _footing(p, g, c, items, combos, cases, pas)
    restrained = p["mode"] == "restrained"
    gam, H, Ha, B = p["gamma"], p["H"], g["Ha"], p["B"]
    steps = Steps()
    checks = []

    def add(ck, group):
        ck["group"] = group
        checks.append(ck)
        return ck

    # ---- stability
    g_ot = max(cases, key=lambda cs: cs["fs_ot_req"] / max(cs["fs_ot"], 1e-9))
    g_sl = max(cases, key=lambda cs: cs["fs_sl_req"] / max(cs["fs_sl"], 1e-9))
    g_br = max(cases, key=lambda cs: (cs["q_max"] / cs["q_allow"]) if cs["stable"] else 1e9)
    ibc = "IBC 1807.2.3"
    add(check(f"Overturning (FS = {g_ot['fs_ot']:.2f} ≥ {g_ot['fs_ot_req']:g})", g_ot["MOT"], g_ot["MR"] / g_ot["fs_ot_req"],
              ref=ibc, unit="ft-lb/ft", note=f"{g_ot['name']}: M_R / FS about the toe"), "stability")
    if p["slab"]:
        g_sl = max(cases, key=lambda cs: cs["H"])
        add(limit("Sliding resisted by the slab on grade (force to the slab)", max(g_sl["H"], 0.0), 0.0, ref=ibc, unit="lb/ft",
                  kind="min", note=f"{g_sl['name']}: design the slab and its connection for this force"), "stability")
    else:
        add(check(f"Sliding (FS = {g_sl['fs_sl']:.2f} ≥ {g_sl['fs_sl_req']:g})", max(g_sl["H"], 0.0), g_sl["resist"] / g_sl["fs_sl_req"],
                  ref=ibc, unit="lb/ft",
                  note=f"{g_sl['name']}: (μN + passive) / FS = ({g_sl['friction']:.0f} + {g_sl['passive']:.0f}) / {g_sl['fs_sl_req']:g}"),
            "stability")
    if g_br["stable"]:
        where = "toe" if g_br["q_toe"] >= g_br["q_heel"] else "heel"
        add(check(f"Soil bearing at the {where}", g_br["q_max"], g_br["q_allow"], ref="IBC 1806.2", unit="psf",
                  note=f"{g_br['name']}: e = {g_br['e'] * 12:.1f} in, "
                       + ("resultant in the middle third" if g_br["kern"] else f"outside the middle third, contact {g_br['contact']:.2f} ft")),
            "stability")
    else:
        add(check("Soil bearing (resultant outside the footing)", 99.0, 1.0, ref="IBC 1806.2", unit="",
                  note=f"{g_br['name']}: the resultant of vertical loads falls outside the base"), "stability")
    if p["middle_third"]:
        w = max(cases, key=lambda cs: abs(cs["e"]))
        add(limit("Resultant within the middle third (|e| ≤ B/6)", abs(w["e"]) * 12, B * 2, ref="Practice (no uplift at the heel)",
                  unit="in", kind="max", note=w["name"]), "stability")

    # ---- steps: pressures and the governing stability case
    steps.head("Lateral earth pressure")
    if c.get("Ka") is not None:
        steps.add("K0 (at rest)" if restrained else "Ka", c["Ka"], "", expr=c["desc"],
                  ref="Jaky" if restrained else ("Rankine" if p["method"] == "rankine" else "Coulomb"))
    steps.add("Horizontal coefficient Kh", c["Kh"], "", expr=c["desc"] if c.get("Ka") is None else "")
    if c["Kv"] > 0:
        steps.add("Vertical coefficient Kv", c["Kv"], "")
    steps.add("Height of the pressure plane at the heel Ha", Ha, "ft", expr="H + heel rise from slope + footing thickness")
    steps.add("Earth thrust Ph = ½·Kh·γ·Ha²", 0.5 * c["Kh"] * gam * Ha ** 2, "lb/ft", expr=f"at Ha/3 = {Ha / 3:.2f} ft above the base")
    if p["q"] > 0:
        steps.add("Surcharge thrust = Kh·q·Ha", c["Kh"] * p["q"] * Ha, "lb/ft", expr=f"at Ha/2 = {Ha / 2:.2f} ft")
    if c["dKh"] > 0:
        if "Kae" in c:
            steps.add("Mononobe-Okabe Kae", c["Kae"], "", expr=f"Coulomb Ka = {c['Ka_coulomb']:.4f}", ref="Mononobe-Okabe")
        steps.add("Seismic increment ΔPae = ½·ΔKh·γ·Ha²", 0.5 * c["dKh"] * gam * Ha ** 2, "lb/ft",
                  expr=f"ΔKh = {c['dKh']:.4f}, at {p['seis_r']:.2f}·Ha", ref="Seed & Whitman")
    if pas["Pp"] > 0:
        steps.add("Passive resistance Pp = ½·pp·(z2² − z1²)", pas["Pp"], "lb/ft",
                  expr=f"z1 = {pas['z1']:.2f} ft neglected, z2 = {pas['z2']:.2f} ft")
    steps.head(f"Stability, governing cases")
    steps.add(f"ΣV ({g_ot['name']})", g_ot["V"], "lb/ft")
    steps.add("Resisting moment M_R about the toe", g_ot["MR"], "ft-lb/ft")
    steps.add("Overturning moment M_OT", g_ot["MOT"], "ft-lb/ft")
    steps.add("FS overturning = M_R / M_OT", g_ot["fs_ot"], "", ref=ibc)
    steps.add(f"Sliding force ({g_sl['name']})", g_sl["H"], "lb/ft")
    if not p["slab"]:
        steps.add("Sliding resistance = μ·ΣV + Pp", g_sl["resist"], "lb/ft", expr=f"{p['mu']:g}·{g_sl['V']:.0f} + {g_sl['passive']:.0f}")
        steps.add("FS sliding", g_sl["fs_sl"], "", ref=ibc)
    if g_br["stable"]:
        steps.add(f"x̄ = (M_R − M_OT)/ΣV ({g_br['name']})", g_br["xbar"], "ft")
        steps.add("e = B/2 − x̄", g_br["e"] * 12, "in", expr=f"B/6 = {B * 2:.1f} in")
        steps.add("q toe / q heel", f"{g_br['q_toe']:.0f} / {g_br['q_heel']:.0f}", "psf",
                  expr="ΣV/B·(1 ± 6e/B)" if g_br["kern"] else "q = 2ΣV/(3x̄), partial contact")

    # ---- stem
    cmu = p["material"] == "cmu"
    code = "TMS 402" if cmu else "ACI 318-19"
    fl_ref = "TMS 402 9.3.2, 9.1.4.4" if cmu else "ACI 318-19 22.2, 21.2.2"
    sh_ref = "TMS 402 9.3.4.1.2" if cmu else "ACI 318-19 Table 22.5.5.1"
    steps.head("Stem")
    for s in stem["sections"]:
        lab = s["label"]
        face = "soil face" if s["face"] == "soil" else "front face"
        barlab = f"#{s['bar']} @ {s['sp']:g} in"
        if lab != "top support" and (s["Mu"] > 1e-6 or lab == "base"):
            nm = "Stem flexure at the base" if lab == "base" else f"Stem flexure, {lab}"
            add(check(nm, s["Mu"], s["phiMn"], ref=fl_ref, unit="kip-ft/ft",
                      note=f"{s['M_combo']} · {barlab} {face}, d = {s['d']:.2f} in"), "stem")
            steps.add(f"Mu, {lab}", s["Mu"], "kip-ft/ft", expr=s["M_combo"], ref="ASCE 7-22 2.3")
            steps.add(f"φMn, {lab}", s["phiMn"], "kip-ft/ft",
                      expr=f"As = {s['As']:.3f} in²/ft, d = {s['d']:.2f} in, a = {s['a']:.2f} in, φ = {s['phi']:.2f}", ref=fl_ref)
        nm = "Stem shear at the base" if lab == "base" else f"Stem shear, {lab}"
        add(check(nm, s["Vu"], s["phiVn"], ref=sh_ref, unit="kip/ft", note=s["V_combo"]), "stem")
        steps.add(f"Vu / φVn, {lab}", f"{s['Vu']:.2f} / {s['phiVn']:.2f}", "kip/ft",
                  expr=(f"Mu/(Vu·dv) = {s['shear_ratio']:.2f}, Anv = {s['Anv']:.1f} in²/ft" if cmu
                        else f"λs = {s['lam_s']:.3f}, ρw = {s['rho']:.4f}"), ref=sh_ref)
        if cmu:
            add(limit(f"Maximum reinforcement, {lab}", s["As"], s["As_max"], ref="TMS 402 9.3.3.2 (εs ≥ 1.5εy)",
                      unit="in²/ft", kind="max"), "stem")
            if p["grout"] == "partial":
                add(limit(f"Stress block within the face shell, {lab}", s["a"], CMU_SHELL, ref="TMS 402 9.3.2 (partial grout)",
                          unit="in", kind="max"), "stem")
        elif lab != "top support":
            add(limit(f"Minimum vertical steel, {lab}", s["As"], 0.0018 * 12 * s["t"],
                      ref="ACI 318-19 13.3.6.1, 7.6.1.1 (≥ 11.6.1)", unit="in²/ft", kind="min", note=barlab), "stem")
            add(limit(f"Bar spacing, {lab}", s["sp"], min(3 * s["t"], 18.0), ref="ACI 318-19 7.7.2.3", unit="in", kind="max"), "stem")
    db_s = BARS[p["stem_bar"]][0]
    if cmu:
        add(limit("Bar diameter ≤ 1/8 nominal wall thickness", db_s, p["cmu_t"] / 8, ref="TMS 402 9.3.3.1", unit="in", kind="max"), "stem")
        lap = cmu_lap(db_s, p["fm"], p["fy"], p["t_bot"], p["stem_sp"])
    else:
        lap = 1.3 * ld_straight(db_s, p["fc"], p["fy"])
    base = stem["sections"][0]
    if not (restrained and p["fixity"] == "pinned"):
        ldh = ldh_hook(db_s, p["fc_ftg"], p["fy"], p["stem_sp"])
        add(limit("Stem dowel hook development in the footing", p["tf"] - p["cover_bot"], ldh, ref="ACI 318-19 25.4.3.1",
                  unit="in", kind="min", note=f"#{p['stem_bar']} standard hook, ldh vs. footing thickness − cover"), "stem")
        steps.add("Hook development ldh of the stem dowels", ldh, "in", expr=f"available {p['tf'] - p['cover_bot']:.1f} in", ref="ACI 318-19 25.4.3.1")
    steps.add("Lap splice of stem bars with the dowels", lap, "in",
              ref="TMS 402 6.1.6.1.1" if cmu else "ACI 318-19 25.5.2.1 (Class B)")
    reaction = None
    if restrained:
        serv = {t: R[t] for t in TYPES if abs(R[t]) > 1e-6}
        fact = max((sum(f.get(t, 0) * R[t] for t in TYPES), _label(f, ("D", "L", "W", "E", "H"))) for f in combos)
        reaction = {"service": {k: round(v, 1) for k, v in serv.items()}, "service_total": round(sum(serv.values()), 1),
                    "factored": round(fact[0], 1), "combo": fact[1], "height": p["hs"]}
        steps.add("Top reaction to the diaphragm (service, by load type)", ", ".join(f"{k} {v:.0f}" for k, v in serv.items()) or "0", "lb/ft",
                  expr=f"prop at {p['hs']:g} ft, base {p['fixity']}")
        steps.add("Top reaction (factored)", fact[0], "lb/ft", expr=fact[1])

    # ---- footing
    fcf = p["fc_ftg"]
    steps.head("Footing")
    f_ref, v_ref = "ACI 318-19 13.3.2, 22.2", "ACI 318-19 Table 22.5.5.1, 13.2.6.2"
    As_min = 0.0018 * 12 * p["tf"]
    if ftg["toe"]:
        t = ftg["toe"]
        add(check("Toe flexure (bottom bars)", t["Mu"], t["phiMn"], ref=f_ref, unit="kip-ft/ft",
                  note=f"{t['M_combo']} · #{p['toe_bar']} @ {p['toe_sp']:g} in, d = {t['d']:.2f} in"), "footing")
        add(check("Toe one-way shear at d from the stem", t["Vu"], t["phiVn"], ref=v_ref, unit="kip/ft", note=t["V_combo"]), "footing")
        add(limit("Toe bars minimum steel", t["As"], As_min, ref="ACI 318-19 7.6.1.1", unit="in²/ft", kind="min"), "footing")
        add(limit("Toe bar spacing", p["toe_sp"], 18.0, ref="ACI 318-19 7.7.2.3", unit="in", kind="max"), "footing")
        add(_development("Toe", p["toe_bar"], p["toe_sp"], p["toe"] * 12 - 3, t, fcf, p["fy"], False), "footing")
        steps.add("Toe: factored soil pressure at the toe", t["qu_max"], "psf", expr=t["M_combo"])
        steps.add("Toe Mu / φMn", f"{t['Mu']:.2f} / {t['phiMn']:.2f}", "kip-ft/ft", ref=f_ref)
        steps.add("Toe Vu / φVc", f"{t['Vu']:.2f} / {t['phiVn']:.2f}", "kip/ft", ref=v_ref)
    if ftg["heel"]:
        hl = ftg["heel"]
        add(check("Heel flexure (top bars)", hl["Mu"], hl["phiMn"], ref=f_ref, unit="kip-ft/ft",
                  note=f"{hl['M_combo']} · #{p['heel_bar']} @ {p['heel_sp']:g} in, d = {hl['d']:.2f} in"
                       + ("" if hl["upward"] else " · upward soil pressure neglected")), "footing")
        add(check("Heel one-way shear at the stem face", hl["Vu"], hl["phiVn"], ref=v_ref + ", 7.4.3.2", unit="kip/ft",
                  note=hl["V_combo"]), "footing")
        add(limit("Heel bars minimum steel", hl["As"], As_min, ref="ACI 318-19 7.6.1.1", unit="in²/ft", kind="min"), "footing")
        add(limit("Heel bar spacing", p["heel_sp"], 18.0, ref="ACI 318-19 7.7.2.3", unit="in", kind="max"), "footing")
        top = p["tf"] - p["cover_top"] - BARS[p["heel_bar"]][0] > 12
        add(_development("Heel", p["heel_bar"], p["heel_sp"], p["heel"] * 12 - 3, hl, fcf, p["fy"], top), "footing")
        steps.add("Heel Mu / φMn", f"{hl['Mu']:.2f} / {hl['phiMn']:.2f}", "kip-ft/ft", expr=hl["M_combo"], ref=f_ref)
        steps.add("Heel Vu / φVc", f"{hl['Vu']:.2f} / {hl['phiVn']:.2f}", "kip/ft", ref=v_ref)
    if ftg["heel_up"]:
        hu = ftg["heel_up"]
        add(check("Heel flexure, net upward pressure (bottom bars)", hu["Mu"], hu["phiMn"], ref=f_ref, unit="kip-ft/ft",
                  note=f"{hu['M_combo']} · bottom (toe) bars continuous under the heel"), "footing")
        add(check("Heel shear, net upward pressure", hu["Vu"], hu["phiVn"], ref=v_ref, unit="kip/ft", note=hu["M_combo"]), "footing")
    if ftg["key"]:
        k = ftg["key"]
        add(check("Shear key flexure (plain concrete)", k["Mu"], k["phiMn"], ref="ACI 318-19 14.5.2.1", unit="kip-ft/ft",
                  note="1.6 × passive pressure on the key; reinforce the key if this fails"), "footing")
        add(check("Shear key shear (plain concrete)", k["Vu"], k["phiVn"], ref="ACI 318-19 14.5.5.1", unit="kip/ft"), "footing")
        steps.add("Key Mu / φMn (plain)", f"{k['Mu']:.2f} / {k['phiMn']:.2f}", "kip-ft/ft", ref="ACI 318-19 14.5.2.1")

    sm = summarize(checks)
    stem_dcr = max((ck["dcr"] for ck in checks if ck["group"] == "stem" and ck["dcr"] is not None), default=0.0)

    # ---- notes
    notes = [
        "All values are per foot of wall. Stability uses service loads with 1.0 × nominal loads and 0.7E (IBC 1807.2.3); "
        "wind is entered at strength level and taken as 0.6W for stability.",
        f"Earth pressure for stability acts on the vertical plane through the back of the heel, height Ha = {Ha:.2f} ft "
        "(to the bottom of the footing; the key depth is not added). The stem is designed for the pressure on the retained height H.",
        "Lateral pressure: " + c["desc"] + ("." if p["use_pv"] or c.get("Ka") is None
                                            else "; its vertical component is neglected."),
        "Backfill is assumed drained: no water pressure, buoyancy or uplift is included.",
        "Lateral pressure from surcharge is treated as H (factor 1.6) and is present in every case; the weight of a live "
        "surcharge over the heel only appears in the cases that include L.",
        f"Passive resistance is ½·{p['pp']:g} pcf·(z2² − z1²) measured from "
        + ("the top of the soil over the toe" if p["use_toe_soil"] else "the top of the footing (soil over the toe neglected)")
        + f", with the top {p['pp_neglect']:g} in neglected, down to the bottom of the " + ("key." if p["key_d"] > 0 else "footing."),
        "Strength design: ASCE 7-22 2.3 combinations with 1.6H; factored soil pressure is found from the factored loads, and "
        "1.6 × the governing service pressure is also checked on the toe.",
        "Heel: designed for the factored weight of soil, surcharge and footing"
        + (" less the factored upward soil pressure." if p["heel_upward"] else "; upward soil pressure is conservatively neglected."),
        "Stem axial load is conservatively neglected in flexural and shear strength; its eccentricity moment is included.",
    ]
    if cmu:
        notes.append(f"CMU stem by TMS 402 strength design (φ = 0.90 flexure, 0.80 shear), {p['grout']} grouted, weight "
                     f"{p.get('stem_psf_used', 0):.0f} psf. Compression width per bar limited to the spacing, 6t and 72 in (5.1.2). "
                     "Out-of-plane shear area Anv = b·d (grouted cells only when partially grouted, with γg = 0.75).")
        notes.append(f"Lap stem bars with the footing dowels {lap:.0f} in minimum (TMS 402 6.1.6.1.1). Horizontal joint or bond-beam "
                     "reinforcement per TMS 402 and the seismic design category is not checked here.")
    else:
        ah = 0.0020 if (p["fy"] >= 60000) else 0.0025
        notes.append(f"Concrete stem designed as a one-way slab (ACI 318-19 13.3.6.1). Provide horizontal steel of at least "
                     f"{ah:.4f}·Ag = {ah * 12 * p['t_bot']:.2f} in²/ft at the base thickness for No. 5 and smaller bars "
                     "(0.0025 for larger, ACI 318-19 11.6.1). Class B lap of the stem bars with the dowels: "
                     f"{lap:.0f} in.")
        notes.append("Stem shear is checked at the top of the footing (not at d above it). Where bars are curtailed, extend "
                     "them d or 12db past the point where they are no longer needed (ACI 318-19 7.7.3.3).")
    if restrained:
        notes.append(f"Restrained wall: the stem is propped at {p['hs']:g} ft with a {p['fixity']} base and at-rest pressure. "
                     "The prop reaction is taken to the floor diaphragm, which must be in place before backfilling. "
                     + ("A fixed base assumes the footing can restrain rotation (uniform EI used for the prop reaction); "
                        "the resulting moment is carried into the soil bearing check." if p["fixity"] == "fixed" else
                        "A pinned base carries no stem moment into the footing."))
        if not p["front_bar"] and not cmu:
            notes.append("No front-face bars are given: the span moment is checked with the soil-face bars at their small depth "
                         "from the soil side.")
    if c["dKh"] > 0:
        notes.append(f"Seismic increment ΔPae = ½·ΔKh·γ·H² with ΔKh = {c['dKh']:.3f}, applied as a trapezoid with its resultant at "
                     f"{p['seis_r']:.2f}·H. Wall inertia and vertical acceleration are neglected. H is factored by {p['seis_hf']:g} "
                     "with 1.0E in the strength combinations.")
    if p["adj_type"] != "none" and p["adj_load"] > 0:
        notes.append("Adjacent " + p["adj_type"] + " load: elastic (Boussinesq) pressure doubled for a rigid wall (NAVFAC DM-7.02), "
                     "applied to the stem height only.")
    if p["ext"] > 0 and p["ext_type"] == "fence":
        notes.append("The weight of the fence above the wall is neglected.")
    if ftg["skipped"]:
        notes.append("The factored resultant falls outside the base for " + ", ".join(ftg["skipped"]) + " (overturning FS below about "
                     "1.8 cannot balance 0.9D + 1.6H); those combinations are replaced by 1.6 × service pressure on the toe.")
    if any(not cs["kern"] for cs in cases if cs["stable"]):
        notes.append("The resultant is outside the middle third in at least one case: part of the heel lifts off and bearing uses "
                     "the reduced contact length.")
    if any(cs["factors"].get("E") or cs["factors"].get("W") for cs in cases) and p["brg_inc"] > 1:
        notes.append(f"Allowable bearing is increased by {p['brg_inc']:g} for cases with wind or seismic.")
    if p["slab"]:
        notes.append("Sliding is taken by a slab on grade bearing against the wall base; friction and passive resistance are not relied on.")
    if p["key_d"] > 0:
        notes.append("The key adds passive resistance over its depth; sliding along an inclined plane from the key is not evaluated.")

    # ---- result tables
    def rnd(v, n=1):
        return round(v, n) if isinstance(v, (int, float)) and math.isfinite(v) else (99.0 if isinstance(v, float) else v)

    resisting = [{"name": it["name"], "type": it["type"], "F": rnd(it["F"]), "arm": rnd(it["arm"], 3), "M": rnd(it["F"] * it["arm"])}
                 for it in items if it["kind"] == "V"]
    overturning = [{"name": it["name"], "type": it["type"], "F": rnd(it["F"]), "arm": rnd(it["arm"], 3), "M": rnd(it["F"] * it["arm"])}
                   for it in items if it["kind"] == "H"]
    case_rows = [{"name": cs["name"], "seismic": cs["seismic"], "V": rnd(cs["V"]), "H": rnd(cs["H"]), "MR": rnd(cs["MR"]),
                  "MOT": rnd(cs["MOT"]), "fs_ot": rnd(cs["fs_ot"], 3), "fs_ot_req": cs["fs_ot_req"], "fs_sl": rnd(cs["fs_sl"], 3),
                  "fs_sl_req": cs["fs_sl_req"], "friction": rnd(cs["friction"]), "passive": rnd(cs["passive"]),
                  "q_toe": rnd(cs["q_toe"]), "q_heel": rnd(cs["q_heel"]), "q_max": rnd(cs["q_max"]) if cs["stable"] else None,
                  "q_allow": rnd(cs["q_allow"]), "e": rnd(cs["e"] * 12, 2), "xbar": rnd(cs["xbar"], 3),
                  "contact": rnd(cs["contact"], 3), "kern": cs["kern"], "stable": cs["stable"],
                  "ok": bool(cs["fs_ot"] >= cs["fs_ot_req"] - 1e-9 and cs["fs_sl"] >= cs["fs_sl_req"] - 1e-9
                             and cs["stable"] and cs["q_max"] <= cs["q_allow"] * (1 + 1e-9))} for cs in cases]
    pressure = {
        "method": "at-rest" if restrained else p["method"], "desc": c["desc"], "Ka": c.get("Ka"), "Kh": round(c["Kh"], 5),
        "Kv": round(c["Kv"], 5), "dKh": round(c["dKh"], 5), "Kae": c.get("Kae"), "Ha": round(Ha, 3),
        "p_base": rnd(c["Kh"] * gam * Ha), "p_stem_base": rnd(c["Kh"] * gam * H), "p_surcharge": rnd(c["Kh"] * p["q"]),
        "Ph": rnd(0.5 * c["Kh"] * gam * Ha ** 2), "Pv": rnd(0.5 * c["Kv"] * gam * Ha ** 2 + c["Kv"] * p["q"] * Ha),
        "seismic": ({"P": rnd(0.5 * c["dKh"] * gam * Ha ** 2), "p_bot": rnd(0.5 * c["dKh"] * gam * Ha * (4 - 6 * p["seis_r"])),
                     "p_top": rnd(0.5 * c["dKh"] * gam * Ha * (6 * p["seis_r"] - 2)), "r": p["seis_r"]} if c["dKh"] > 0 else None),
        "passive": {"Pp": rnd(pas["Pp"]), "z1": round(pas["z1"], 3), "z2": round(pas["z2"], 3), "surf": pas["surf"],
                    "p_bot": rnd(p["pp"] * pas["z2"]), "p_top": rnd(p["pp"] * pas["z1"])},
        "stem": [{"y1": round(a, 3), "y2": round(b, 3), "p1": rnd(pa), "p2": rnd(pb), "type": t, "label": lb}
                 for a, b, pa, pb, t, lb in sl.pieces if lb != "adjacent"]
                + ([{"label": "adjacent", "type": "H", "points": [[round(a, 3), rnd(pa)] for a, b, pa, pb, t, lb in sl.pieces if lb == "adjacent"]
                     + [[round(H, 3), 0.0]]}] if any(pc[5] == "adjacent" for pc in sl.pieces) else []),
    }
    gb = g_br
    bars = {"stem": f"#{p['stem_bar']} @ {p['stem_sp']:g}", "toe": f"#{p['toe_bar']} @ {p['toe_sp']:g}",
            "heel": f"#{p['heel_bar']} @ {p['heel_sp']:g}",
            "front": f"#{p['front_bar']} @ {p['front_sp']:g}" if p["front_bar"] else None,
            "sections": [{"y": s["y"], "bars": f"#{s['bar']} @ {s['sp']:g}"} for s in p["sections"]],
            "stem_d": round(base["d"], 3), "stem_cover": p["stem_cover"], "cover_bot": p["cover_bot"], "cover_top": p["cover_top"]}
    stem_out = {
        "material": p["material"], "code": code, "lap": round(lap, 1),
        "sections": [{k: (round(v, 4) if isinstance(v, float) else v) for k, v in s.items()} for s in stem["sections"]],
        "diagram": {"y": [round(e["y"], 3) for e in stem["grid"]], "Mpos": [round(e["Mpos"], 4) for e in stem["grid"]],
                    "Mneg": [round(e["Mneg"], 4) for e in stem["grid"]], "V": [round(e["V"], 4) for e in stem["grid"]]},
        "reaction": reaction,
    }
    ftg_out = {k: ({kk: (round(vv, 4) if isinstance(vv, float) else vv) for kk, vv in v.items()} if isinstance(v, dict) else v)
               for k, v in ftg.items()}
    geom = {k: (round(v, 4) if isinstance(v, float) else v) for k, v in g.items()}
    geom.update(mode=p["mode"], fixity=p["fixity"], material=p["material"], surcharge=p["q"], cmu_t=p.get("cmu_t"),
                slab=p["slab"], footing_t=p["tf"], key_depth=p["key_d"], key_width=p["key_w"], toe_soil_in=p["toe_soil"])
    return {
        "ok": sm["ok"], "max_dcr": sm["max_dcr"], "governing": sm["governing"], "checks": checks, "steps": steps.list(),
        "notes": notes, "geometry": geom, "pressure": pressure, "bars": bars,
        "stability": {"resisting": resisting, "overturning": overturning, "cases": case_rows,
                      "governing": {"overturning": g_ot["name"], "sliding": g_sl["name"], "bearing": g_br["name"]}},
        "fs_ot": round(g_ot["fs_ot"], 3), "fs_ot_req": g_ot["fs_ot_req"], "fs_sl": round(g_sl["fs_sl"], 3),
        "fs_sl_req": g_sl["fs_sl_req"], "q_max": rnd(gb["q_max"]) if gb["stable"] else None, "q_toe": rnd(gb["q_toe"]),
        "q_heel": rnd(gb["q_heel"]), "q_allow": rnd(gb["q_allow"]), "e": rnd(gb["e"] * 12, 2), "kern": gb["kern"],
        "contact": rnd(gb["contact"], 3), "bearing_seg": [rnd(v, 3) for v in gb["seg"]], "stem_dcr": stem_dcr,
        "stem": stem_out, "footing": ftg_out, "combos": [_label(f, ("D", "L", "W", "E", "H")) for f in combos],
    }


# ----------------------------------------------------------------------------- design
def _bar_options(cmu=False, tn=12):
    sizes = [b for b in (4, 5, 6, 7, 8) if not cmu or BARS[b][0] <= tn / 8 + 1e-9]
    spacings = (48, 40, 32, 24, 16, 8) if cmu else (18, 16, 12, 10, 8, 6)
    opts = [(b, s) for b in sizes for s in spacings]
    # least steel first, with a small preference for spacings of 12 in or more
    return sorted(opts, key=lambda o: (BARS[o[0]][1] * 12 / o[1] * (1.0 if o[1] >= 12 else 1.06), o[0]))


def _pick(m, bar_key, sp_key, options, relevant):
    """Lightest bars for which every relevant check passes. Returns the result or None."""
    for b, s in options:
        m[bar_key], m[sp_key] = f"#{b}", s
        try:
            r = analyze(m)
        except DesignError:
            continue
        if all(ck["ok"] for ck in r["checks"] if relevant(ck)):
            return r
    return None


def design(model: dict, count=4):
    """Choose the stem bars (thickening the stem if no bars work), then proportion the footing
    (toe, heel, thickness and, if sliding needs it, a key) for overturning, sliding and
    bearing and choose the toe and heel bars. Returns passing options, least concrete first."""
    m0 = dict(model or {})
    if str(m0.get("stem_material") or "").lower() in ("cmu", "masonry"):
        m0["stem_spacing"] = 16                               # replaced below; must sit on the 8 in module
    p0 = normalize(m0)
    H = p0["H"]
    cmu = p0["material"] == "cmu"
    restrained = p0["mode"] == "restrained"
    tf0 = max(12, 2 * math.ceil(H * 12 / 10 / 2))            # about H/10, even inches

    # 1. stem: its demands do not depend on the footing (the dowel hook is handled with the thickness)
    not_hook = lambda ck: ck["group"] == "stem" and "hook" not in ck["name"]            # noqa: E731
    stem = None
    for grow in range(10):
        ms = dict(m0, footing_t=max(tf0, 24))
        if cmu:
            if p0["cmu_t"] + 2 * grow > 12:
                break
            ms.update(cmu_t=p0["cmu_t"] + 2 * grow, cmu_d=m0.get("cmu_d") if not grow else None)
        else:
            ms["t_bot"] = p0["t_bot"] + 2 * grow
        opts = _bar_options(cmu, ms.get("cmu_t", 12))
        if restrained and not cmu:
            ok = _pick(ms, "stem_bar", "stem_spacing", opts,
                       lambda ck: not_hook(ck) and "span" not in ck["name"] and "top support" not in ck["name"])
            ok = ok and _pick(ms, "front_bar", "front_spacing", opts, not_hook)
        else:
            ok = _pick(ms, "stem_bar", "stem_spacing", opts, not_hook)
        if ok:
            keys = ["stem_bar", "stem_spacing"] + (["cmu_t", "cmu_d"] if cmu else ["t_bot"]) \
                + (["front_bar", "front_spacing"] if restrained and not cmu else [])
            stem = {k: ms.get(k) for k in keys}
            break
    if stem is None:
        return []
    m1 = dict(m0, **stem)
    p1 = normalize(m1)
    tb = p1["t_bot"] / 12
    if not (restrained and p1["fixity"] == "pinned"):
        ldh = ldh_hook(BARS[p1["stem_bar"]][0], p1["fc_ftg"], p1["fy"], p1["stem_sp"])
        tf0 = max(tf0, 2 * math.ceil((ldh + p1["cover_bot"]) / 2))

    def stable(mm):
        ot, sld, brg, kern = _quick(normalize(mm))
        return ot <= 1 + 1e-9, sld <= 1 + 1e-9, brg <= 1 + 1e-9 and (kern or not p0["middle_third"])

    def proportion(ratio, tf, with_key):
        B = max(round(0.3 * H * 4) / 4, tb + 0.5)
        while B <= 1.6 * H + 8:
            toe = round(ratio * B * 4) / 4
            heel = round((B - toe - tb) * 4) / 4
            if heel >= 0:
                mm = dict(m1, toe=toe, heel=heel, footing_t=tf, key_depth=0, key_x=None)
                ot, sld, brg = stable(mm)
                if ot and brg and sld:
                    return mm
                if ot and brg and with_key:
                    for kd in (6, 12, 18):
                        mk = dict(mm, key_depth=kd, key_width=max(12, p0["key_w"]), key_x=toe)
                        if all(stable(mk)):
                            return mk
            B += 0.25
        return None

    fo = [o for o in _bar_options() if BARS[o[0]][1] * 12 / o[1] <= 0.9]        # beyond this, thicken the footing
    out, seen = [], set()
    for ratio in (0.3, 0.2, 0.4, 0.1, 0.5):
        for with_key in (False, True):
            for tf in range(tf0, tf0 + 16, 2):
                mm = proportion(ratio, tf, with_key)
                if mm is None:
                    break
                key = (mm["toe"], mm["heel"], tf, mm["key_depth"])
                if key in seen:
                    break
                if _pick(mm, "toe_bar", "toe_spacing", fo,
                         lambda ck: ck["name"].startswith("Toe") or "net upward" in ck["name"]) is None:
                    continue
                r = _pick(mm, "heel_bar", "heel_spacing", fo, lambda ck: ck["group"] == "footing")
                if r is None or not r["ok"]:
                    continue
                seen.add(key)
                vol = r["geometry"]["B"] * tf / 12 + mm["key_depth"] / 12 * mm.get("key_width", 12) / 12
                o = {"toe": mm["toe"], "heel": mm["heel"], "footing_t": tf, "B": round(r["geometry"]["B"], 3),
                     "key_depth": mm["key_depth"], "key_width": mm.get("key_width", p0["key_w"]),
                     "key_x": mm["toe"] if mm["key_depth"] else None,
                     "toe_bar": mm["toe_bar"], "toe_spacing": mm["toe_spacing"],
                     "heel_bar": mm["heel_bar"], "heel_spacing": mm["heel_spacing"],
                     "fs_ot": r["fs_ot"], "fs_sl": r["fs_sl"], "q_max": r["q_max"], "max_dcr": round(r["max_dcr"], 3),
                     "governing": r["governing"], "concrete": round(vol, 3)}
                o.update({k: v for k, v in stem.items() if k != "cmu_d"})
                if "cmu_t" in stem:
                    o["cmu_d"] = stem.get("cmu_d")
                out.append(o)
                break
    out.sort(key=lambda o: (o["concrete"] + 0.5 * o["key_depth"] / 12, o["B"]))
    return out[:count]
