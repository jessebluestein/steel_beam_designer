"""Small ASCE 7-22 load tools: seismic wall anchorage (12.11), seismic force on nonstructural
components (Chapter 13) and live load reduction (4.7, 4.8)."""
from __future__ import annotations

import math

from .common import DesignError, num, Steps

IE = {"I": 1.0, "II": 1.0, "III": 1.25, "IV": 1.5}


# ---------------------------------------------------------------- wall anchorage
def wall_anchorage(model):
    SDS = num(model.get("SDS"), "SDS", 0.01, 5)
    Ie = IE.get(str(model.get("risk", "II")), 1.0)
    w = num(model.get("wall_weight"), "Wall weight", 1)            # psf
    hw = num(model.get("wall_height"), "Wall height between supports", 1)   # ft, base to diaphragm
    hp = num(model.get("parapet"), "Parapet height", 0, default=0)
    sp = num(model.get("spacing"), "Anchor spacing", 0.1, default=4)
    flexible = bool(model.get("flexible", True))
    Lf = num(model.get("Lf"), "Flexible diaphragm span", 0, default=0)
    z = num(model.get("z"), "Anchor height z", 0, default=hw)
    h = num(model.get("h"), "Roof height h", 0.1, default=hw)
    if z > h:
        raise DesignError("Anchor height z cannot exceed the roof height h.")

    st = Steps()
    st.head("Wall out-of-plane force")
    fw = max(0.4 * SDS * Ie * w, 0.1 * w)
    st.add("Fp wall", fw, "psf", f"max(0.4 × {SDS:g} × {Ie:g} × {w:g}, 0.10 × {w:g})", "ASCE 7 12.11.1")

    st.head("Anchorage force")
    trib = (hw + hp) ** 2 / (2 * hw)
    st.add("Tributary wall height", trib, "ft", f"({hw:g} + {hp:g})² / (2 × {hw:g}), roof reaction of the wall with its parapet")
    Wp = w * trib                      # plf
    st.add("Tributary wall weight Wp", Wp, "plf", f"{w:g} psf × {trib:g} ft")
    ka = min(2.0, 1.0 + Lf / 100) if flexible else 1.0
    st.add("ka", ka, "", f"1.0 + {Lf:g}/100 ≤ 2.0" if flexible else "1.0, not a flexible diaphragm", "ASCE 7 Eq. 12.11-2")
    Fp = 0.4 * SDS * ka * Ie * Wp
    st.add("Fp", Fp, "plf", f"0.4 × {SDS:g} × {ka:.2f} × {Ie:g} × {Wp:.0f}", "ASCE 7 Eq. 12.11-1")
    red = 1.0
    if not flexible and z < h:
        red = (1 + 2 * z / h) / 3
        Fp *= red
        st.add("Height reduction", red, "", f"(1 + 2 × {z:g}/{h:g}) / 3", "ASCE 7 12.11.2.1")
    Fmin = 0.2 * ka * Ie * Wp
    st.add("Minimum Fp", Fmin, "plf", f"0.2 × {ka:.2f} × {Ie:g} × {Wp:.0f}", "ASCE 7 12.11.2.1")
    Fline = max(Fp, Fmin)
    Fa = Fline * sp / 1000
    st.add("Force per anchor", Fa, "kip", f"{Fline:.0f} plf × {sp:g} ft")
    st.add("Steel elements of the anchorage", 1.4 * Fa, "kip", "1.4 × force per anchor", "ASCE 7 12.11.2.2.2")

    notes = ["Forces are strength level (E). For ASD multiply by 0.7.",
             "Applies to structural walls of concrete or masonry and their anchorage to diaphragms; SDC C and above must also meet 12.11.2.2 (continuous ties, no toenails or cross-grain bending, embedded straps, eccentric anchors).",
             "The 1.4 factor applies to steel elements of the anchorage system other than anchor bolts and reinforcing steel."]
    if sp > 4:
        notes.append("Anchor spacing exceeds 4 ft: the wall must be designed to span between anchors (12.11.2.1).")
    return {"ok": True, "Ie": Ie, "wall_psf": fw, "trib": trib, "Wp": Wp, "ka": ka, "reduction": red, "Fp_plf": Fline,
            "min_governs": Fmin > Fp, "F_anchor": Fa, "F_anchor_asd": 0.7 * Fa, "F_steel": 1.4 * Fa, "wall_M": fw * hw ** 2 / 8,
            "steps": st.list(), "notes": notes}


# ---------------------------------------------------------------- nonstructural components
def component(model):
    SDS = num(model.get("SDS"), "SDS", 0.01, 5)
    Ip = num(model.get("Ip"), "Component importance factor Ip", 1.0, 1.5, default=1.0)
    Wp = num(model.get("Wp"), "Component operating weight Wp", 0.001)
    z = num(model.get("z"), "Attachment height z", 0, default=0)
    h = num(model.get("h"), "Average roof height h", 0.1)
    if z > h:
        z = h
    CAR = num(model.get("CAR"), "Resonance ductility factor CAR", 0.5, 4, default=1.0)
    Rpo = num(model.get("Rpo"), "Component strength factor Rpo", 1, 5, default=1.5)
    Om = num(model.get("omega0p"), "Anchorage overstrength Ω0p", 1, 3, default=2.0)
    Ta = model.get("Ta")
    R, Om0, Ie = model.get("R"), model.get("omega0"), model.get("Ie")

    st = Steps()
    st.head("Amplification with height")
    if z <= 0:
        Hf = 1.0
        st.add("Hf", Hf, "", "component at or below grade", "ASCE 7 13.3.1.1")
    elif Ta not in (None, ""):
        Ta = num(Ta, "Approximate period Ta", 0.01)
        a1 = min(2.5, 1 / Ta)
        a2 = max(0.0, 1 - (0.4 / Ta) ** 2)
        Hf = 1 + a1 * (z / h) + a2 * (z / h) ** 10
        st.add("a1", a1, "", f"1/{Ta:g} ≤ 2.5")
        st.add("a2", a2, "", f"1 − (0.4/{Ta:g})² ≥ 0")
        st.add("Hf", Hf, "", f"1 + a1 ({z:g}/{h:g}) + a2 ({z:g}/{h:g})^10", "ASCE 7 Eq. 13.3-4")
    else:
        Hf = 1 + 2.5 * z / h
        st.add("Hf", Hf, "", f"1 + 2.5 × {z:g}/{h:g} (period unknown)", "ASCE 7 Eq. 13.3-5")
    if z <= 0:
        Rmu = 1.0
        st.add("Rμ", Rmu, "", "1.0 at or below grade")
    elif all(v not in (None, "") for v in (R, Om0)):
        R, Om0 = num(R, "R", 1), num(Om0, "Ω0", 1)
        Ie = num(Ie, "Ie", 1, 1.5, default=1.0)
        Rmu = max(1.3, math.sqrt(1.1 * R / (Ie * Om0)))
        st.add("Rμ", Rmu, "", f"√(1.1 × {R:g} / ({Ie:g} × {Om0:g})) ≥ 1.3", "ASCE 7 Eq. 13.3-6")
    else:
        Rmu = 1.3
        st.add("Rμ", Rmu, "", "1.3 (structural system not specified)", "ASCE 7 13.3.1.2")

    st.head("Design force")
    base = SDS * Ip * Wp
    Fp = 0.4 * base * (Hf / Rmu) * (CAR / Rpo)
    st.add("Fp", Fp, "kip", f"0.4 × {SDS:g} × {Ip:g} × {Wp:g} × ({Hf:.2f}/{Rmu:.2f}) × ({CAR:g}/{Rpo:g})", "ASCE 7 Eq. 13.3-1")
    Fmax, Fmin = 1.6 * base, 0.3 * base
    st.add("Maximum", Fmax, "kip", "1.6 SDS Ip Wp", "ASCE 7 Eq. 13.3-2")
    st.add("Minimum", Fmin, "kip", "0.3 SDS Ip Wp", "ASCE 7 Eq. 13.3-3")
    Fd = min(Fmax, max(Fmin, Fp))
    governs = "maximum" if Fp > Fmax else "minimum" if Fp < Fmin else "Eq. 13.3-1"
    Fv = 0.2 * SDS * Wp
    st.add("Vertical force", Fv, "kip", f"± 0.2 × {SDS:g} × {Wp:g}", "ASCE 7 13.3.1.2")
    st.add("Anchorage to concrete or masonry", Om * Fd, "kip", f"Ω0p × Fp = {Om:g} × {Fd:.3f}", "ASCE 7 13.4.2")

    out = {"ok": True, "Hf": Hf, "Rmu": Rmu, "Fp_eq": Fp, "Fp_max": Fmax, "Fp_min": Fmin, "Fp": Fd, "governs": governs,
           "Fp_over_Wp": Fd / Wp, "Fp_asd": 0.7 * Fd, "Fv": Fv, "F_anchor": Om * Fd, "omega0p": Om}
    # overturning of a floor-mounted unit on four anchors
    hc, bx = model.get("cg_height"), model.get("anchor_spacing")
    if hc not in (None, "") and bx not in (None, ""):
        hc, bx = num(hc, "Height of centre of gravity", 0), num(bx, "Anchor spacing", 0.01)
        n = num(model.get("anchors_per_side"), "Anchors per side", 1, default=2)
        T = (Fd * hc - (0.9 * Wp - Fv) * bx / 2) / bx / n
        st.head("Anchor forces (rigid unit, strength level)")
        st.add("Tension per anchor", T, "kip", f"[Fp × {hc:g} − (0.9 Wp − Fv) × {bx:g}/2] / {bx:g} / {n:g}", "0.9D − Ev + Eh")
        st.add("Shear per anchor", Fd / (2 * n), "kip", f"Fp / {2 * n:g} anchors")
        out.update(T_anchor=max(0.0, T), V_anchor=Fd / (2 * n), uplift=T > 0)
    out["steps"] = st.list()
    out["notes"] = ["Forces are strength level. For ASD multiply by 0.7.",
                    "CAR, Rpo and Ω0p come from ASCE 7-22 Table 13.5-1 (architectural) or Table 13.6-1 (mechanical and electrical); enter the values for the component and whether it is supported at or below grade.",
                    "Fp acts at the component centre of gravity in any horizontal direction, with the vertical force acting up or down at the same time.",
                    "Ω0p applies to anchors in concrete or masonry where required by 13.4.2; ductile steel elements are designed for Fp."]
    return out


# ---------------------------------------------------------------- live load reduction
KLL = {"interior_column": 4, "exterior_column": 4, "edge_column_cantilever": 3, "corner_column_cantilever": 2,
       "edge_beam": 2, "interior_beam": 2, "other": 1}
KLL_LABEL = {"interior_column": "Interior column (4)", "exterior_column": "Exterior column without cantilever slab (4)",
             "edge_column_cantilever": "Edge column with cantilever slab (3)", "corner_column_cantilever": "Corner column with cantilever slab (2)",
             "edge_beam": "Edge beam without cantilever slab (2)", "interior_beam": "Interior beam (2)", "other": "All other members (1)"}


def _floor(row, i):
    nm = str(row.get("name") or f"Member {i + 1}")
    Lo = num(row.get("Lo"), f"{nm}: Lo", 0)
    AT = num(row.get("AT"), f"{nm}: tributary area", 0)
    el = row.get("element", "interior_beam")
    if el not in KLL:
        raise DesignError(f"{nm}: unknown element type.")
    k = KLL[el]
    floors = int(num(row.get("floors"), f"{nm}: floors supported", 1, default=1))
    occ = row.get("occupancy", "general")
    AI = k * AT
    why, L = "", Lo
    basic = Lo * min(1.0, 0.25 + 15 / math.sqrt(AI)) if AI >= 400 else Lo      # 4.7.2 without its floor
    if occ == "assembly":
        why = "assembly use: no reduction (4.7.5)"
    elif occ == "garage":
        if floors >= 2:
            L, why = max(0.8 * Lo, basic), "passenger garage, two or more floors: 20%, not below the 4.7.2 value (4.7.4)"
        else:
            why = "passenger garage: no reduction (4.7.4)"
    elif Lo > 100:
        if floors >= 2:
            L, why = max(0.8 * Lo, basic), "Lo > 100 psf, two or more floors: 20%, not below the 4.7.2 value (4.7.3)"
        else:
            why = "Lo > 100 psf: no reduction (4.7.3)"
    elif AI < 400:
        why = "KLL·AT < 400 sq ft: no reduction (4.7.2)"
    else:
        f = 0.25 + 15 / math.sqrt(AI)
        fl = 0.5 if floors == 1 else 0.4
        f = min(1.0, max(fl, f))
        L, why = f * Lo, f"0.25 + 15/√{AI:.0f}" + (f", floor {fl:g}" if abs(f - fl) < 1e-12 else "")
    return {"name": nm, "kind": "floor", "Lo": Lo, "AT": AT, "KLL": k, "AI": AI, "L": L, "factor": L / Lo if Lo else 1.0,
            "basis": why, "load": L * AT / 1000}


def _roof(row, i):
    nm = str(row.get("name") or f"Member {i + 1}")
    Lo = num(row.get("Lo"), f"{nm}: Lo", 0, default=20)
    AT = num(row.get("AT"), f"{nm}: tributary area", 0)
    F = num(row.get("slope"), f"{nm}: roof slope", 0, default=0.25)     # inches of rise per foot
    if abs(Lo - 20) > 1e-9:
        return {"name": nm, "kind": "roof", "Lo": Lo, "AT": AT, "R1": 1.0, "R2": 1.0, "L": Lo, "factor": 1.0,
                "basis": "Lo is not 20 psf: occupiable or special-purpose roof, reduce as a floor (4.8.3)", "load": Lo * AT / 1000}
    R1 = 1.0 if AT <= 200 else 0.6 if AT >= 600 else 1.2 - 0.001 * AT
    R2 = 1.0 if F <= 4 else 0.6 if F >= 12 else 1.2 - 0.05 * F
    Lr = Lo * R1 * R2
    basis = f"R1 = {R1:.2f}, R2 = {R2:.2f}"
    if abs(Lo - 20) < 1e-9:
        if Lr < 12:
            Lr, basis = 12.0, basis + ", 12 psf minimum"
    return {"name": nm, "kind": "roof", "Lo": Lo, "AT": AT, "R1": R1, "R2": R2, "L": Lr, "factor": Lr / Lo if Lo else 1.0,
            "basis": basis, "load": Lr * AT / 1000}


def live_reduction(model):
    rows = model.get("rows") or []
    if not rows:
        raise DesignError("Add at least one member.")
    out = [(_roof if r.get("kind") == "roof" else _floor)(r, i) for i, r in enumerate(rows)]
    return {"ok": True, "rows": out,
            "notes": ["Floors: L = Lo (0.25 + 15/√(KLL·AT)), not less than 0.50 Lo for members supporting one floor or 0.40 Lo for two or more (ASCE 7-22 Eq. 4.7-1).",
                      "Roofs: Lr = Lo R1 R2 with 12 ≤ Lr ≤ 20 psf for ordinary roofs (ASCE 7-22 Eq. 4.8-1). Slope is rise in inches per foot.",
                      "One-way slabs: the tributary area is limited to the span times 1.5 times the span (4.7.6)."]}


def meta():
    return {"elements": [{"key": k, "label": v} for k, v in KLL_LABEL.items()]}
