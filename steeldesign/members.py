"""AISC 360-22 member strength for rolled and HSS shapes (LRFD).

Chapters covered
  B4   width-to-thickness classification (Tables B4.1a and B4.1b)
  D2   tension yielding and rupture
  E3   flexural buckling            E4  torsional and flexural-torsional buckling
  E5   single angles                E7  members with slender elements
  F2   compact I-shapes and channels, major axis
  F3   I-shapes with noncompact or slender flanges
  F4   I-shapes with noncompact webs
  F6   I-shapes and channels, minor axis
  F7   rectangular HSS              F8  round HSS and pipe
  F9   tees (WT, MT, ST)
  G2   I-shapes and channels        G4  rectangular HSS     G5  round HSS
  G6   minor-axis shear of I-shapes and channels

Units: kip, inch, ksi. Moments in kip-in.
"""
from __future__ import annotations

import math

from . import materials, shapes
from .common import E, G, DesignError

PHI_C = 0.90
PHI_B = 0.90
PHI_T_Y = 0.90
PHI_T_R = 0.75

I_SHAPES = ("W", "HP", "M", "S")
CHANNELS = ("C", "MC")
TEES = ("WT", "MT", "ST")


def _fcr_e3(Fy, Fe):
    """Eq. E3-2 / E3-3."""
    if Fe <= 0:
        return 0.0, "E3-3"
    if Fy / Fe <= 2.25:
        return 0.658 ** (Fy / Fe) * Fy, "E3-2"
    return 0.877 * Fe, "E3-3"


def _be(b, lam, lam_r, Fy, Fcr, c1, c2):
    """Effective width of a slender element, Eq. E7-2 / E7-3."""
    if Fcr <= 0 or lam <= lam_r * math.sqrt(Fy / Fcr):
        return b
    Fel = (c2 * lam_r / lam) ** 2 * Fy                       # Eq. E7-5
    r = math.sqrt(Fel / Fcr)
    return max(0.0, b * (1 - c1 * r) * r)


class Member:
    """A shape with a steel grade. Builds every applicable strength."""

    def __init__(self, shape: str, grade: str | None = None, Fy=None, Fu=None,
                 orientation: str = "stem_down"):
        self.s = shapes.get(shape)
        self.name = self.s["shape"]
        self.family = self.s["family"]
        mat = materials.resolve(grade, self.family, Fy, Fu)
        self.grade, self.Fy, self.Fu = mat["grade"], mat["Fy"], mat["Fu"]
        self.orientation = orientation
        s = self.s
        self.A = s["A"]
        self.W = s["W"]
        self.Ix = s["Ix"]
        self.Iy = s["Iy"]
        self.rx = s["rx"]
        self.ry = s["ry"]
        self.Sx = s["Sx"]
        self.Zx = s["Zx"]
        self.Sy = s.get("Sy")
        self.Zy = s.get("Zy")
        self.J = s.get("J")
        self.Cw = s.get("Cw") or 0.0
        if self.family == "2L":
            single = shapes.get(self._single_angle_name())
            self.J = 2 * single["J"]
            self.Cw = 0.0
            self.single = single

    # ------------------------------------------------------------------ util
    @property
    def root(self):
        return math.sqrt(E / self.Fy)

    def _single_angle_name(self):
        n = self.name[1:]  # drop the leading "2"
        for suf in ("LLBB", "SLBB"):
            if n.endswith(suf):
                n = n[: -len(suf)]
        parts = n.split("x")
        return "x".join(parts[:3])

    @property
    def depth(self):
        s = self.s
        return s.get("d") or s.get("Ht") or s.get("OD")

    def describe(self):
        """Key properties for display."""
        keys = ["W", "A", "d", "bf", "tw", "tf", "Ht", "B", "tdes", "OD", "b", "t", "Ix", "Zx",
                "Sx", "rx", "Iy", "Zy", "Sy", "ry", "J", "Cw", "rts", "ho", "kdes", "y", "x",
                "rz", "ro", "H", "bf/2tf", "h/tw", "b/t", "h/t", "D/t"]
        out = {k: self.s[k] for k in keys if self.s.get(k) not in (None, "")}
        if self.family == "2L":
            out["J"] = self.J
        return out

    # ========================================================== classification
    def classify_compression(self):
        """Table B4.1a: list of elements {name, b, t, lam, lam_r, slender, c1, c2, count}."""
        s, r = self.s, self.root
        f = self.family
        els = []
        if f in I_SHAPES:
            els.append(dict(name="flange", b=s["bf"] / 2, t=s["tf"], lam=s["bf/2tf"], lam_r=0.56 * r,
                            c1=0.22, c2=1.49, count=4, case="Case 1"))
            h = s["h/tw"] * s["tw"]
            els.append(dict(name="web", b=h, t=s["tw"], lam=s["h/tw"], lam_r=1.49 * r,
                            c1=0.18, c2=1.31, count=1, case="Case 5"))
        elif f in CHANNELS:
            els.append(dict(name="flange", b=s["bf"], t=s["tf"], lam=s["bf"] / s["tf"], lam_r=0.56 * r,
                            c1=0.22, c2=1.49, count=2, case="Case 1"))
            h = s["d"] - 2 * s["k"]
            els.append(dict(name="web", b=h, t=s["tw"], lam=h / s["tw"], lam_r=1.49 * r,
                            c1=0.18, c2=1.31, count=1, case="Case 5"))
        elif f in TEES:
            els.append(dict(name="flange", b=s["bf"] / 2, t=s["tf"], lam=s["bf"] / (2 * s["tf"]),
                            lam_r=0.56 * r, c1=0.22, c2=1.49, count=2, case="Case 1"))
            els.append(dict(name="stem", b=s["d"], t=s["tw"], lam=s["d"] / s["tw"], lam_r=0.75 * r,
                            c1=0.22, c2=1.49, count=1, case="Case 4"))
        elif f == "L":
            t = s["t"]
            for nm, b in (("long leg", s["d"]), ("short leg", s["b"])):
                els.append(dict(name=nm, b=b, t=t, lam=b / t, lam_r=0.45 * r, c1=0.22, c2=1.49,
                                count=1, case="Case 3"))
        elif f == "2L":
            t = s["t"]
            for nm, b in (("long leg", s["d"]), ("short leg", s["b"])):
                els.append(dict(name=nm, b=b, t=t, lam=b / t, lam_r=0.45 * r, c1=0.22, c2=1.49,
                                count=2, case="Case 3"))
        elif f == "HSS":
            t = s["tdes"]
            els.append(dict(name="wall b", b=s["b"], t=t, lam=s["b/t"], lam_r=1.40 * r,
                            c1=0.20, c2=1.38, count=2, case="Case 6"))
            els.append(dict(name="wall h", b=s["h"], t=t, lam=s["h/t"], lam_r=1.40 * r,
                            c1=0.20, c2=1.38, count=2, case="Case 6"))
        elif f in ("HSSR", "PIPE"):
            els.append(dict(name="wall", b=s["OD"], t=s["tdes"], lam=s["D/t"], lam_r=0.11 * E / self.Fy,
                            c1=None, c2=None, count=1, case="Case 9"))
        for e in els:
            e["slender"] = e["lam"] > e["lam_r"]
        return els

    # ============================================================ compression
    def compression(self, Lcx, Lcy, Lcz=None, angle_conn="concentric", steps=None):
        """Design compressive strength. Lengths in inches. Returns dict.

        angle_conn applies to single angles only: 'long' or 'short' (connected through one
        leg, Section E5) or 'concentric'.
        """
        s, Fy, f = self.s, self.Fy, self.family
        Lcz = Lcy if Lcz in (None, "") else Lcz
        out = {"modes": []}
        Ag = self.A

        def add_mode(name, Fe, eq, slender_ratio=None):
            out["modes"].append({"mode": name, "Fe": Fe, "eq": eq, "KL_r": slender_ratio})

        # flexural buckling, E3
        if f == "L" and angle_conn in ("long", "short"):
            # E5: angles connected through one leg
            long_leg, short_leg = max(s["d"], s["b"]), min(s["d"], s["b"])
            equal = abs(long_leg - short_leg) < 1e-6
            # geometric-axis radii: the axis parallel to the long leg has the smaller r
            r_par_long, r_par_short = min(s["rx"], s["ry"]), max(s["rx"], s["ry"])
            if angle_conn == "long" or equal:
                ra = r_par_long                       # axis parallel to the connected leg
                L_r = Lcx / ra
                kl = 72 + 0.75 * L_r if L_r <= 80 else min(32 + 1.25 * L_r, 200.0)   # E5-1 / E5-2 (<= 200)
                eq = "E5-1" if L_r <= 80 else "E5-2"
            else:
                ra = r_par_short
                L_r = Lcx / ra
                kl = 72 + 0.75 * L_r if L_r <= 80 else min(32 + 1.25 * L_r, 200.0)
                kl += 4 * ((long_leg / short_leg) ** 2 - 1)                         # E5(b) increase
                kl = max(kl, 0.95 * Lcx / s["rz"])
                eq = "E5-1/E5-2 (b)"
            add_mode("E5 effective slenderness", math.pi ** 2 * E / kl ** 2, eq, kl)
        elif f == "L":
            kl = Lcx / s["rz"]
            add_mode("flexural (z-axis)", math.pi ** 2 * E / kl ** 2, "E3-4", kl)
            if abs(s["d"] - s["b"]) < 1e-6 and Lcz and s.get("Iw") and s.get("ro") and s.get("H"):
                # equal-leg angle: symmetric about the major principal axis w, so flexural-
                # torsional buckling follows E4-3 with w in place of the symmetry axis
                rw = math.sqrt(s["Iw"] / s["A"])
                Few = math.pi ** 2 * E / (Lcz / rw) ** 2
                Fez = (math.pi ** 2 * E * (s.get("Cw") or 0) / Lcz ** 2 + G * s["J"]) / (s["A"] * s["ro"] ** 2)
                H = s["H"]
                Fe = (Few + Fez) / (2 * H) * (1 - math.sqrt(max(0.0, 1 - 4 * Few * Fez * H / (Few + Fez) ** 2)))
                add_mode("flexural-torsional", Fe, "E4-3")
        else:
            klx, kly = Lcx / self.rx, Lcy / self.ry
            add_mode("flexural (x-axis)", math.pi ** 2 * E / klx ** 2, "E3-4", klx)
            add_mode("flexural (y-axis)", math.pi ** 2 * E / kly ** 2, "E3-4", kly)

        # torsional / flexural-torsional, E4
        if f in I_SHAPES and Lcz > 0:
            Fe = (math.pi ** 2 * E * self.Cw / Lcz ** 2 + G * self.J) / (self.Ix + self.Iy)  # E4-2
            add_mode("torsional", Fe, "E4-2")
        elif f in CHANNELS + TEES + ("2L",) and Lcz > 0:
            ro, H = s["ro"], s["H"]
            Fez = (math.pi ** 2 * E * self.Cw / Lcz ** 2 + G * self.J) / (Ag * ro ** 2)       # E4-9
            if f in CHANNELS:  # symmetric about x
                Fes = math.pi ** 2 * E / (Lcx / self.rx) ** 2
            else:              # tees and double angles symmetric about y
                Fes = math.pi ** 2 * E / (Lcy / self.ry) ** 2
            Fe = (Fes + Fez) / (2 * H) * (1 - math.sqrt(max(0.0, 1 - 4 * Fes * Fez * H / (Fes + Fez) ** 2)))
            add_mode("flexural-torsional", Fe, "E4-3")

        gov = min(out["modes"], key=lambda m: m["Fe"])
        Fe = gov["Fe"]
        Fcr, eq = _fcr_e3(Fy, Fe)
        out.update(Fe=Fe, Fcr=Fcr, mode=gov["mode"], eq_fcr=eq)

        # slender elements, E7
        els = self.classify_compression()
        Ae = Ag
        if f in ("HSSR", "PIPE"):
            Dt = s["D/t"]
            if Dt > 0.11 * E / Fy:
                if Dt > 0.45 * E / Fy:
                    raise DesignError(f"{self.name}: D/t exceeds 0.45E/Fy; not permitted for compression.")
                Ae = (0.038 * E / (Fy * Dt) + 2.0 / 3.0) * Ag                       # E7-6
        else:
            for e in els:
                if not e["slender"]:
                    continue
                be = _be(e["b"], e["lam"], e["lam_r"], Fy, Fcr, e["c1"], e["c2"])
                e["be"] = be
                Ae -= e["count"] * (e["b"] - be) * e["t"]
        out["Ae"] = Ae
        out["slender"] = Ae < Ag - 1e-9
        out["elements"] = els
        Pn = Fcr * Ae
        out["Pn"] = Pn
        out["phiPn"] = PHI_C * Pn
        out["KL_r_max"] = max((m["KL_r"] or 0) for m in out["modes"])
        if f == "2L":
            out["note"] = ("Double angles: connectors assumed close enough that the modified "
                           "slenderness of Section E6 does not govern.")
        if steps is not None:
            steps.head("Compression (Chapter E)")
            for m in out["modes"]:
                lbl = f"Fe, {m['mode']}"
                if m["KL_r"]:
                    steps.add(f"Lc/r, {m['mode']}", m["KL_r"], "", ref="E2")
                steps.add(lbl, m["Fe"], "ksi", ref=f"Eq. {m['eq']}")
            steps.add("Fcr", Fcr, "ksi", expr="0.658^(Fy/Fe) Fy" if eq == "E3-2" else "0.877 Fe",
                      ref=f"Eq. {eq}")
            if out["slender"]:
                steps.add("Ae (slender elements)", Ae, "in²", ref="Section E7")
            steps.add("φc Pn", out["phiPn"], "kip", expr="0.90 Fcr Ae", ref="Eq. E3-1 / E7-1")
        return out

    # ============================================================== flexure
    def flexure_class(self):
        """Flange and web classification for flexure (Table B4.1b)."""
        s, r, f = self.s, self.root, self.family
        if f in I_SHAPES + CHANNELS:
            lam_f = s["bf/2tf"] if f in I_SHAPES else s["bf"] / s["tf"]
            lam_w = s["h/tw"] if f in I_SHAPES else (s["d"] - 2 * s["k"]) / s["tw"]
            return dict(lam_f=lam_f, lam_pf=0.38 * r, lam_rf=1.0 * r,
                        lam_w=lam_w, lam_pw=3.76 * r, lam_rw=5.70 * r)
        if f == "HSS":
            return dict(lam_f=s["b/t"], lam_pf=1.12 * r, lam_rf=1.40 * r,
                        lam_w=s["h/t"], lam_pw=2.42 * r, lam_rw=5.70 * r)
        if f in ("HSSR", "PIPE"):
            return dict(lam=s["D/t"], lam_p=0.07 * E / self.Fy, lam_r=0.31 * E / self.Fy)
        if f in TEES:
            return dict(lam_f=s["bf"] / (2 * s["tf"]), lam_pf=0.38 * r, lam_rf=1.0 * r,
                        lam_w=s["d"] / s["tw"], lam_pw=0.84 * r, lam_rw=1.52 * r)
        return {}

    @staticmethod
    def _cls(lam, lp, lr):
        if lam <= lp:
            return "compact"
        if lam <= lr:
            return "noncompact"
        return "slender"

    def ltb_params(self, axis="x"):
        """Lp, Lr (in) for display; None when LTB does not apply."""
        f = self.family
        if axis != "x":
            return None
        if f in I_SHAPES + CHANNELS:
            p = self._i_params()
            return {"Lp": p["Lp"], "Lr": p["Lr"]}
        if f == "HSS":
            p = self._hss_ltb()
            return {"Lp": p[0], "Lr": p[1]}
        if f in TEES:
            p = self._tee_ltb()
            return {"Lp": p[0], "Lr": p[1]}
        return None

    # ---- I-shapes and channels, major axis
    def _i_params(self):
        s, Fy = self.s, self.Fy
        c = self.flexure_class()
        f = self.family
        Mp = Fy * self.Zx
        web = self._cls(c["lam_w"], c["lam_pw"], c["lam_rw"])
        flange = self._cls(c["lam_f"], c["lam_pf"], c["lam_rf"])
        ho = s["ho"]
        if f in CHANNELS:
            cc = ho / 2 * math.sqrt(self.Iy / self.Cw)                              # F2-8b
        else:
            cc = 1.0
        rts = s["rts"]
        p = dict(Mp=Mp, web=web, flange=flange, c=cc, rts=rts, ho=ho, **c)
        if web == "compact":
            Lp = 1.76 * self.ry * math.sqrt(E / Fy)                                 # F2-5
            a = self.J * cc / (self.Sx * ho)
            rr = 0.7 * Fy / E
            Lr = 1.95 * rts / rr * math.sqrt(a + math.sqrt(a * a + 6.76 * rr * rr))  # F2-6
            p.update(Lp=Lp, Lr=Lr, Mmax=Mp, FL=0.7 * Fy, kind="F2")
        elif web == "noncompact":
            Myc = Fy * self.Sx
            hc_tw = c["lam_w"]
            ratio = Mp / Myc
            if hc_tw <= c["lam_pw"]:
                Rpc = ratio
            else:
                Rpc = min(ratio, ratio - (ratio - 1) * (hc_tw - c["lam_pw"]) / (c["lam_rw"] - c["lam_pw"]))  # F4-9b
            aw = (hc_tw * s["tw"]) * s["tw"] / (s["bf"] * s["tf"])
            rt = s["bf"] / math.sqrt(12 * (1 + aw / 6))                              # F4-11
            FL = 0.7 * Fy
            Lp = 1.1 * rt * math.sqrt(E / Fy)                                        # F4-7
            a = self.J / (self.Sx * ho)
            Lr = 1.95 * rt * (E / FL) * math.sqrt(a + math.sqrt(a * a + 6.76 * (FL / E) ** 2))  # F4-8
            p.update(Lp=Lp, Lr=Lr, Mmax=Rpc * Myc, FL=FL, Rpc=Rpc, rt=rt, kind="F4")
        else:
            raise DesignError(f"{self.name} has a slender web at Fy = {Fy:g} ksi (Section F5 not implemented).")
        return p

    def _i_flb(self, p):
        """Compression flange local buckling, F3.2 / F4.3. Returns (Mn, eq)."""
        lam, lp, lr = p["lam_f"], p["lam_pf"], p["lam_rf"]
        Mmax = p["Mmax"]
        FL = p["FL"]
        if lam <= lp:
            return Mmax, None
        if lam <= lr:
            return Mmax - (Mmax - FL * self.Sx) * (lam - lp) / (lr - lp), ("F3-1" if p["kind"] == "F2" else "F4-13")
        kc = min(max(4 / math.sqrt(p["lam_w"]), 0.35), 0.76)
        return 0.9 * E * kc * self.Sx / lam ** 2, ("F3-2" if p["kind"] == "F2" else "F4-14")

    def _i_ltb_base(self, p, Lb):
        """LTB strength for Cb = 1 (not capped). Returns (Mn_cb1, eq, state)."""
        if Lb <= p["Lp"]:
            return p["Mmax"], "F2-1" if p["kind"] == "F2" else "F4-1", "yielding"
        Mmax, FL, Sx = p["Mmax"], p["FL"], self.Sx
        if Lb <= p["Lr"]:
            mn = Mmax - (Mmax - FL * Sx) * (Lb - p["Lp"]) / (p["Lr"] - p["Lp"])
            return mn, "F2-2" if p["kind"] == "F2" else "F4-2", "inelastic LTB"
        r = p["rts"] if p["kind"] == "F2" else p["rt"]
        s2 = (Lb / r) ** 2
        Fcr = math.pi ** 2 * E / s2 * math.sqrt(1 + 0.078 * self.J * p["c"] / (Sx * p["ho"]) * s2)
        return Fcr * Sx, "F2-3" if p["kind"] == "F2" else "F4-3", "elastic LTB"

    # ---- rectangular HSS
    def _hss_ltb(self):
        Mp = self.Fy * self.Zx
        JA = math.sqrt(self.J * self.A)
        Lp = 0.13 * E * self.ry * JA / Mp                                             # F7-12
        Lr = 2 * E * self.ry * JA / (0.7 * self.Fy * self.Sx)                         # F7-13
        return Lp, Lr

    def _hss_flexure(self, axis):
        """F7.1-F7.3 strength (no LTB). Returns (Mn, eq, state)."""
        s, Fy, r = self.s, self.Fy, self.root
        t = s["tdes"]
        if axis == "x":
            Z, S, I = self.Zx, self.Sx, self.Ix
            bf, hw = s["b"], s["h"]
            Hout, Bout = s["Ht"], s["B"]
        else:
            Z, S, I = self.Zy, self.Sy, self.Iy
            bf, hw = s["h"], s["b"]
            Hout, Bout = s["B"], s["Ht"]
        Mp = Fy * Z
        lam_f, lam_w = bf / t, hw / t
        res = [(Mp, "F7-1", "yielding")]
        lpf, lrf = 1.12 * r, 1.40 * r
        if lpf < lam_f <= lrf:
            mn = Mp - (Mp - Fy * S) * (3.57 * lam_f * math.sqrt(Fy / E) - 4.0)        # F7-2
            res.append((min(mn, Mp), "F7-2", "flange local buckling"))
        elif lam_f > lrf:
            be = min(bf, 1.92 * t * r * (1 - 0.38 / lam_f * r))                      # F7-4
            dA = (bf - be) * t
            yc = (Hout - t) / 2
            A = self.A
            ybar = dA * yc / (A - dA)
            Ie = I - dA * yc ** 2 - (A - dA) * ybar ** 2
            Se = Ie / (Hout / 2 + ybar)
            res.append((Fy * Se, "F7-3", "flange local buckling"))
        lpw, lrw = 2.42 * r, 5.70 * r
        if lpw < lam_w <= lrw:
            mn = Mp - (Mp - Fy * S) * (0.305 * lam_w * math.sqrt(Fy / E) - 0.738)     # F7-5
            res.append((min(mn, Mp), "F7-5", "web local buckling"))
        elif lam_w > lrw:
            raise DesignError(f"{self.name}: slender web for flexure (F7.3c) is not implemented.")
        return min(res, key=lambda x: x[0])

    # ---- tees
    def _tee_ltb(self):
        s, Fy = self.s, self.Fy
        Lp = 1.76 * self.ry * math.sqrt(E / Fy)                                       # F9-8
        Lr = 1.95 * (E / Fy) * math.sqrt(self.Iy * self.J) / self.Sx * math.sqrt(
            2.36 * (Fy / E) * s["d"] * self.Sx / self.J + 1)                         # F9-9
        return Lp, Lr

    def _tee_mcr(self, Lb, stem_comp):
        s = self.s
        B = 2.3 * (s["d"] / Lb) * math.sqrt(self.Iy / self.J)
        if stem_comp:
            B = -B
        return 1.95 * E / Lb * math.sqrt(self.Iy * self.J) * (B + math.sqrt(1 + B * B))  # F9-10

    def _tee(self, Lb, stem_comp):
        s, Fy = self.s, self.Fy
        My = Fy * self.Sx
        res = []
        if not stem_comp:
            Mp = min(Fy * self.Zx, 1.6 * My)                                          # F9-2
            res.append((Mp, "F9-2", "yielding"))
            Lp, Lr = self._tee_ltb()
            if Lb > Lp:
                if Lb <= Lr:
                    res.append((Mp - (Mp - My) * (Lb - Lp) / (Lr - Lp), "F9-6", "inelastic LTB"))
                else:
                    res.append((self._tee_mcr(Lb, False), "F9-7", "elastic LTB"))
            c = self.flexure_class()
            lam, lp, lr = c["lam_f"], c["lam_pf"], c["lam_rf"]
            Sxc = self.Ix / s["y"]
            if lp < lam <= lr:
                res.append((min(Mp - (Mp - 0.7 * Fy * Sxc) * (lam - lp) / (lr - lp), 1.6 * My), "F9-14", "flange local buckling"))
            elif lam > lr:
                res.append((0.7 * E * Sxc / lam ** 2, "F9-15", "flange local buckling"))
        else:
            res.append((My, "F9-4", "yielding"))
            if Lb > 0:
                res.append((self._tee_mcr(Lb, True), "F9-10", "LTB"))
            r = self.root
            dtw = s["d"] / s["tw"]
            if dtw <= 0.84 * r:
                Fcr = Fy
            elif dtw <= 1.52 * r:
                Fcr = (1.43 - 0.515 * dtw * math.sqrt(Fy / E)) * Fy                   # F9-17
            else:
                Fcr = 1.52 * E / dtw ** 2                                              # F9-18
            res.append((Fcr * self.Sx, "F9-16", "stem local buckling"))
        return min(res, key=lambda x: x[0])

    # ---- public flexure API
    def flexure_parts(self, axis="x", Lb=0.0, comp="top"):
        """Pieces to evaluate Mn for many Cb values at once.

        Returns (base, cap, uses_cb, eq_base, state_base, eq_cap, state_cap):
            Mn(Cb) = min(Cb*base if uses_cb else base, cap)
        comp: which flange is in compression ('top' or 'bottom'); matters for tees.
        """
        f = self.family
        if axis == "y":
            mn, eq, st = self.flexure_minor()
            return mn, mn, False, eq, st, eq, st
        if f in I_SHAPES + CHANNELS:
            p = self._i_params()
            base, eq, st = self._i_ltb_base(p, Lb)
            flb, eqf = self._i_flb(p)
            cap, eqc, stc = p["Mmax"], eq if st == "yielding" else ("F2-1" if p["kind"] == "F2" else "F4-1"), "yielding"
            if flb < cap - 1e-9:
                cap, eqc, stc = flb, eqf, "flange local buckling"
            return base, cap, True, eq, st, eqc, stc
        if f == "HSS":
            cap, eqc, stc = self._hss_flexure("x")
            Lp, Lr = self._hss_ltb()
            Mp = self.Fy * self.Zx
            if Lb <= Lp:
                return cap, cap, False, eqc, stc, eqc, stc
            if Lb <= Lr:
                base = Mp - (Mp - 0.7 * self.Fy * self.Sx) * (Lb - Lp) / (Lr - Lp)   # F7-10
                return base, cap, True, "F7-10", "inelastic LTB", eqc, stc
            base = 2 * E * math.sqrt(self.J * self.A) / (Lb / self.ry)                # F7-11
            return base, cap, True, "F7-11", "elastic LTB", eqc, stc
        if f in ("HSSR", "PIPE"):
            mn, eq, st = self._round_flexure()
            return mn, mn, False, eq, st, eq, st
        if f in TEES:
            flange_top = self.orientation != "stem_up"
            stem_comp = (comp == "top") != flange_top
            mn, eq, st = self._tee(max(Lb, 1e-6), stem_comp)
            return mn, mn, False, eq, st, eq, st
        raise DesignError(f"Flexure is not implemented for {self.name} ({f}).")

    def _round_flexure(self):
        s, Fy = self.s, self.Fy
        Dt = s["D/t"]
        if Dt > 0.45 * E / Fy:
            raise DesignError(f"{self.name}: D/t exceeds 0.45E/Fy (F8 limit).")
        Mp = Fy * self.Zx
        if Dt <= 0.07 * E / Fy:
            return Mp, "F8-1", "yielding"
        if Dt <= 0.31 * E / Fy:
            return min(Mp, (0.021 * E / Dt + Fy) * self.Sx), "F8-2", "local buckling"
        return 0.33 * E / Dt * self.Sx, "F8-3", "local buckling"

    def flexure(self, axis="x", Lb=0.0, Cb=1.0, comp="top"):
        """Design flexural strength. Lb in inches. Returns dict."""
        base, cap, uses_cb, eqb, stb, eqc, stc = self.flexure_parts(axis, Lb, comp)
        ltb = Cb * base if uses_cb else base
        if ltb < cap - 1e-9:
            Mn, eq, st = ltb, eqb, stb
        else:
            Mn, eq, st = cap, eqc, stc
        return {"Mn": Mn, "phiMn": PHI_B * Mn, "eq": eq, "limit_state": st}

    def flexure_minor(self):
        """Minor-axis bending. Returns (Mn, eq, state)."""
        s, Fy, f = self.s, self.Fy, self.family
        if f in I_SHAPES + CHANNELS:
            Mp = min(Fy * self.Zy, 1.6 * Fy * self.Sy)                                # F6-1
            c = self.flexure_class()
            lam, lp, lr = c["lam_f"], c["lam_pf"], c["lam_rf"]
            if lam <= lp:
                return Mp, "F6-1", "yielding"
            if lam <= lr:
                return Mp - (Mp - 0.7 * Fy * self.Sy) * (lam - lp) / (lr - lp), "F6-2", "flange local buckling"
            return 0.69 * E / lam ** 2 * self.Sy, "F6-3", "flange local buckling"
        if f == "HSS":
            return self._hss_flexure("y")
        if f in ("HSSR", "PIPE"):
            return self._round_flexure()
        if f in TEES:
            # flange tips in compression; treat as F6 on the flange (conservative: Sy)
            Mp = min(Fy * self.Zy, 1.6 * Fy * self.Sy)
            c = self.flexure_class()
            lam, lp, lr = c["lam_f"], c["lam_pf"], c["lam_rf"]
            if lam <= lp:
                return Mp, "F6-1", "yielding"
            if lam <= lr:
                return Mp - (Mp - 0.7 * Fy * self.Sy) * (lam - lp) / (lr - lp), "F6-2", "flange local buckling"
            return 0.69 * E / lam ** 2 * self.Sy, "F6-3", "flange local buckling"
        raise DesignError(f"Minor-axis flexure is not implemented for {self.name}.")

    # ================================================================ shear
    def shear(self, axis="x", Lv=None):
        """Design shear strength. Returns dict with phiVn, Vn, phi, Cv, Aw, eq."""
        s, Fy, f, r = self.s, self.Fy, self.family, self.root
        if axis == "x":
            if f in I_SHAPES + CHANNELS + TEES:
                if f in TEES:
                    Aw, htw, kv = s["d"] * s["tw"], s["d"] / s["tw"], 1.2
                    return self._shear_cv2(Aw, htw, kv, "G2.2 (tee stem, kv = 1.2)")
                htw = s["h/tw"] if f in I_SHAPES else (s["d"] - 2 * s["k"]) / s["tw"]
                Aw = s["d"] * s["tw"]
                kv = 5.34
                if f in I_SHAPES and htw <= 2.24 * r:
                    phi, Cv1, eq = 1.00, 1.0, "G2-2"
                else:
                    phi = 0.90
                    lim = 1.10 * math.sqrt(kv * E / Fy)
                    Cv1, eq = (1.0, "G2-3") if htw <= lim else (lim / htw, "G2-4")
                Vn = 0.6 * Fy * Aw * Cv1
                return {"Vn": Vn, "phiVn": phi * Vn, "phi": phi, "Cv": Cv1, "Aw": Aw, "eq": eq,
                        "h_tw": htw, "kv": kv}
            if f == "HSS":
                t = s["tdes"]
                return self._shear_cv2(2 * s["h"] * t, s["h/t"], 5.0, "G4-1")
        else:
            if f in I_SHAPES + CHANNELS + TEES:
                nfl = 1 if f in TEES else 2
                Aw = nfl * s["bf"] * s["tf"]
                lam = s["bf"] / (2 * s["tf"]) if f not in CHANNELS else s["bf"] / s["tf"]
                return self._shear_cv2(Aw, lam, 1.2, "G6-1")
            if f == "HSS":
                t = s["tdes"]
                return self._shear_cv2(2 * s["b"] * t, s["b/t"], 5.0, "G4-1")
        if f in ("HSSR", "PIPE"):
            Dt = s["D/t"]
            D = s["OD"]
            Fcr = 0.78 * E / Dt ** 1.5                                                  # G5-2b
            if Lv:
                Fcr = max(Fcr, 1.60 * E / (math.sqrt(Lv / D) * Dt ** 1.25))            # G5-2a
            Fcr = min(Fcr, 0.6 * Fy)
            Vn = Fcr * self.A / 2
            return {"Vn": Vn, "phiVn": 0.9 * Vn, "phi": 0.9, "Cv": Fcr / (0.6 * Fy), "Aw": self.A / 2,
                    "eq": "G5-1", "kv": None, "h_tw": Dt}
        raise DesignError(f"Shear is not implemented for {self.name}.")

    def _shear_cv2(self, Aw, htw, kv, eq):
        Fy = self.Fy
        a = math.sqrt(kv * E / Fy)
        if htw <= 1.10 * a:
            Cv2 = 1.0                                                                  # G2-9
        elif htw <= 1.37 * a:
            Cv2 = 1.10 * a / htw                                                       # G2-10
        else:
            Cv2 = 1.51 * kv * E / (htw ** 2 * Fy)                                      # G2-11
        Vn = 0.6 * Fy * Aw * Cv2
        return {"Vn": Vn, "phiVn": 0.9 * Vn, "phi": 0.9, "Cv": Cv2, "Aw": Aw, "eq": eq,
                "h_tw": htw, "kv": kv}

    # ============================================================== tension
    def tension(self, An=None, U=1.0, steps=None):
        """D2 tension yielding and rupture. An defaults to Ag (welded, no holes)."""
        Ag = self.A
        An = Ag if An in (None, "") else float(An)
        if An > Ag + 1e-9:
            raise DesignError("Net area An cannot exceed the gross area.")
        Ae = U * An
        y = PHI_T_Y * self.Fy * Ag
        r = PHI_T_R * self.Fu * Ae
        return {"phiPn_y": y, "phiPn_r": r, "phiPn": min(y, r), "Ae": Ae, "An": An, "U": U,
                "governs": "yielding" if y <= r else "rupture"}


def _hss_wall(s):
    return s.get("tdes")
