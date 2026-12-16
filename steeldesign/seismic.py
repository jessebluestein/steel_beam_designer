"""ASCE 7-22 seismic base shear by the Equivalent Lateral Force procedure (Section 12.8),
vertical distribution of forces, story shears and overturning, diaphragm design forces
(12.10.1.1) and the Seismic Design Category (11.6).

Input units: ft, kip. Spectral accelerations in g.
"""
from __future__ import annotations

import math

from .common import DesignError, Steps, num

# Table 12.2-1 (selected systems): R, Ω0, Cd
SYSTEMS = {
    "wood_wsp_bearing": ("Light-frame (wood) walls with wood structural panels, bearing wall (A.15)", 6.5, 3.0, 4.0),
    "wood_wsp_frame": ("Light-frame (wood) walls with wood structural panels, building frame (B.22)", 7.0, 2.5, 4.5),
    "light_other": ("Light-frame walls with shear panels of other materials, bearing wall (A.17)", 2.0, 2.5, 2.0),
    "rc_special_wall_bearing": ("Special reinforced concrete shear walls, bearing wall (A.1)", 5.0, 2.5, 5.0),
    "rc_special_wall_frame": ("Special reinforced concrete shear walls, building frame (B.4)", 6.0, 2.5, 5.0),
    "masonry_special_bearing": ("Special reinforced masonry shear walls, bearing wall (A.7)", 5.0, 2.5, 3.5),
    "steel_scbf": ("Steel special concentrically braced frames (B.2)", 6.0, 2.0, 5.0),
    "steel_ocbf": ("Steel ordinary concentrically braced frames (B.3)", 3.25, 2.0, 3.25),
    "steel_brbf": ("Steel buckling-restrained braced frames (B.25)", 8.0, 2.5, 5.0),
    "steel_ebf": ("Steel eccentrically braced frames (B.1)", 8.0, 2.0, 4.0),
    "steel_smf": ("Steel special moment frames (C.1)", 8.0, 3.0, 5.5),
    "steel_imf": ("Steel intermediate moment frames (C.3)", 4.5, 3.0, 4.0),
    "steel_omf": ("Steel ordinary moment frames (C.4)", 3.5, 3.0, 3.0),
    "rc_smf": ("Special reinforced concrete moment frames (C.5)", 8.0, 3.0, 5.5),
    "steel_r3": ("Steel systems not specifically detailed for seismic resistance (H)", 3.0, 3.0, 3.0),
    "steel_cantilever_special": ("Steel special cantilever column systems (G.1)", 2.5, 1.25, 2.5),
    "custom": ("Custom R, Ω0, Cd", None, None, None),
}

# approximate period parameters, Table 12.8-2
PERIOD = {
    "steel_mrf": ("Steel moment-resisting frames", 0.028, 0.8),
    "concrete_mrf": ("Concrete moment-resisting frames", 0.016, 0.9),
    "steel_ebf_brbf": ("Steel eccentrically braced / buckling-restrained braced frames", 0.03, 0.75),
    "other": ("All other structural systems", 0.02, 0.75),
}
IE = {"I": 1.0, "II": 1.0, "III": 1.25, "IV": 1.5}


def _cu(sd1):
    """Table 12.8-1 coefficient for the upper limit on the calculated period."""
    pts = [(0.1, 1.7), (0.15, 1.6), (0.2, 1.5), (0.3, 1.4), (0.4, 1.4)]
    if sd1 <= 0.1:
        return 1.7
    if sd1 >= 0.3:
        return 1.4
    for (a, ca), (b, cb) in zip(pts, pts[1:]):
        if a <= sd1 <= b:
            return ca + (cb - ca) * (sd1 - a) / (b - a)
    return 1.4


def sdc(SDS, SD1, S1, risk):
    """Seismic Design Category, Section 11.6 and Tables 11.6-1, 11.6-2."""
    if S1 >= 0.75:
        return "F" if risk == "IV" else "E"

    def cat(v, lims):
        i = sum(v >= x for x in lims)
        return (["A", "B", "C", "D"] if risk != "IV" else ["A", "C", "D", "D"])[i]

    a = cat(SDS, (0.167, 0.33, 0.50))
    b = cat(SD1, (0.067, 0.133, 0.20))
    return max(a, b)


def analyze(model: dict) -> dict:
    SDS = num(model.get("SDS"), "SDS", 0, 5)
    SD1 = num(model.get("SD1"), "SD1", 0, 5)
    S1 = num(model.get("S1", 0.0), "S1", 0, 5, default=0.0)
    TL = num(model.get("TL", 8.0), "TL", 1, 20, default=8.0)
    risk = str(model.get("risk") or "II")
    if risk not in IE:
        raise DesignError("Risk category must be I, II, III or IV.")
    Ie = IE[risk]
    sysk = model.get("system") or "wood_wsp_bearing"
    if sysk not in SYSTEMS:
        raise DesignError("Unknown seismic force-resisting system.")
    label, R, O0, Cd = SYSTEMS[sysk]
    if sysk == "custom":
        R = num(model.get("R"), "R", 1, 12)
        O0 = num(model.get("omega0"), "Ω0", 1, 5)
        Cd = num(model.get("Cd"), "Cd", 1, 12)
    pk = model.get("period_type") or "other"
    if pk not in PERIOD:
        raise DesignError("Unknown structure type for the approximate period.")
    _, Ct, x = PERIOD[pk]
    levels = []
    for k, lv in enumerate(model.get("levels") or []):
        levels.append({"name": str(lv.get("name") or f"Level {k + 1}"),
                       "h": num(lv.get("h"), f"Level {k + 1} height above base", 0.1, 2000),
                       "w": num(lv.get("w"), f"Level {k + 1} weight", 0, 1e7)})
    if not levels:
        raise DesignError("Add at least one level (height above the base and seismic weight).")
    levels.sort(key=lambda l: l["h"])
    if any(b["h"] - a["h"] < 1e-6 for a, b in zip(levels, levels[1:])):
        raise DesignError("Level heights must be distinct.")
    W = sum(l["w"] for l in levels)
    if W <= 0:
        raise DesignError("Total seismic weight must be positive.")
    hn = levels[-1]["h"]

    st = Steps()
    st.head("Period (12.8.2)")
    Ta = Ct * hn ** x
    st.add("Ta", Ta, "s", expr=f"Ct hn^x = {Ct} × {hn:g}^{x}", ref="Eq. 12.8-8")
    Cu = _cu(SD1)
    T_user = model.get("T")
    if T_user not in (None, "", 0):
        Tc = num(T_user, "Calculated period T", 0.01, 20)
        T = min(Tc, Cu * Ta)
        st.add("Cu Ta", Cu * Ta, "s", expr=f"{Cu:.2f} × Ta", ref="Table 12.8-1")
        st.add("T", T, "s", expr="min(T calculated, Cu Ta)", ref="12.8.2")
    else:
        Tc = None
        T = Ta
        st.add("T", T, "s", expr="Ta (no calculated period given)", ref="12.8.2")

    st.head("Seismic response coefficient (12.8.1.1)")
    RI = R / Ie
    Cs1 = SDS / RI
    st.add("Cs", Cs1, "", expr="SDS / (R / Ie)", ref="Eq. 12.8-3")
    Cs_max = SD1 / (T * RI) if T <= TL else SD1 * TL / (T ** 2 * RI)
    st.add("Cs,max", Cs_max, "", expr="SD1 / (T R/Ie)" if T <= TL else "SD1 TL / (T² R/Ie)",
           ref="Eq. 12.8-4" if T <= TL else "Eq. 12.8-5")
    Cs_min = max(0.044 * SDS * Ie, 0.01)
    st.add("Cs,min", Cs_min, "", expr="max(0.044 SDS Ie, 0.01)", ref="Eq. 12.8-6")
    if S1 >= 0.6:
        c7 = 0.5 * S1 / RI
        st.add("Cs,min (S1 ≥ 0.6g)", c7, "", expr="0.5 S1 / (R/Ie)", ref="Eq. 12.8-7")
        Cs_min = max(Cs_min, c7)
    Cs = max(min(Cs1, Cs_max), Cs_min)
    governs = "Eq. 12.8-3" if Cs == Cs1 else ("upper limit" if Cs == Cs_max else "minimum")
    st.add("Cs used", Cs, "", ref=governs)
    V = Cs * W
    st.add("V", V, "kip", expr=f"Cs W = {Cs:.4f} × {W:,.1f}", ref="Eq. 12.8-1")

    st.head("Vertical distribution (12.8.3)")
    k = 1.0 if T <= 0.5 else (2.0 if T >= 2.5 else 1.0 + (T - 0.5) / 2.0)
    st.add("k", k, "", expr="1 for T ≤ 0.5 s, 2 for T ≥ 2.5 s, linear between", ref="12.8.3")
    den = sum(l["w"] * l["h"] ** k for l in levels)
    rows = []
    for l in levels:
        cvx = l["w"] * l["h"] ** k / den
        rows.append({"name": l["name"], "h": l["h"], "w": l["w"], "whk": l["w"] * l["h"] ** k, "Cvx": cvx, "Fx": cvx * V})
    # story shear, overturning, diaphragm forces (top down)
    shear, sumw = 0.0, 0.0
    for i in range(len(rows) - 1, -1, -1):
        r = rows[i]
        shear += r["Fx"]
        sumw += r["w"]
        r["Vx"] = shear
        fpx = shear / sumw * r["w"] if sumw > 0 else 0.0
        lo, hi = 0.2 * SDS * Ie * r["w"], 0.4 * SDS * Ie * r["w"]
        r["Fpx_calc"] = fpx
        r["Fpx"] = min(max(fpx, lo), hi)
        r["Fpx_governs"] = "minimum 0.2 SDS Ie wpx" if fpx < lo else ("maximum 0.4 SDS Ie wpx" if fpx > hi else "Eq. 12.10-1")
    for i, r in enumerate(rows):
        base_h = rows[i - 1]["h"] if i > 0 else 0.0
        r["story_h"] = r["h"] - base_h
        r["M_ot"] = sum(q["Fx"] * (q["h"] - base_h) for q in rows[i:])   # at the bottom of this story
    category = sdc(SDS, SD1, S1, risk)
    notes = [
        f"System: {label}. R = {R:g}, Ω0 = {O0:g}, Cd = {Cd:g} (ASCE 7-22 Table 12.2-1). Confirm the system is permitted and "
        f"within its height limit for Seismic Design Category {category}.",
        "Forces are strength level (E). For allowable stress design use 0.7E; the vertical effect is Ev = 0.2 SDS D.",
        "Equivalent Lateral Force procedure, Section 12.8. Check Table 12.6-1 for whether ELF is permitted (irregularities, T > 3.5 Ts).",
        "Diaphragm forces Fpx per 12.10.1.1 (not the alternative 12.10.3 procedure). Apply ρ and Ω0 (collectors) separately.",
        "Drift is checked with the calculated period without the Cu Ta cap if desired (12.8.6.2).",
    ]
    return {
        "ok": True, "name": str(model.get("name") or "Seismic"), "SDS": SDS, "SD1": SD1, "S1": S1, "TL": TL, "risk": risk, "Ie": Ie,
        "system": sysk, "system_label": label, "R": R, "omega0": O0, "Cd": Cd, "Ta": Ta, "Cu": Cu, "T": T, "T_calc": Tc,
        "Cs": Cs, "Cs_eq": Cs1, "Cs_max": Cs_max, "Cs_min": Cs_min, "Cs_governs": governs, "W": W, "V": V, "V_asd": 0.7 * V, "k": k,
        "levels": rows[::-1], "sdc": category, "Ev_factor": 0.2 * SDS, "M_base": rows[0]["M_ot"],
        "steps": st.list(), "notes": notes,
    }


def meta():
    return {"systems": [{"key": k, "label": v[0], "R": v[1], "omega0": v[2], "Cd": v[3]} for k, v in SYSTEMS.items()],
            "period_types": [{"key": k, "label": v[0], "Ct": v[1], "x": v[2]} for k, v in PERIOD.items()]}
