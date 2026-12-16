"""ASCE 7-22 snow loads (Chapter 7): flat and sloped roof loads, the low-slope minimum,
rain-on-snow surcharge, unbalanced loads on gable roofs, drifts at roof steps, parapets and
roof projections, and sliding snow.

ASCE 7-22 ground snow loads pg are reliability-targeted, strength-level values that depend on
the risk category. There is no snow importance factor, the load factor on S is 1.0 and
allowable stress design uses 0.7S. Everything returned here is strength level unless the key
ends in ``_asd``.

Units: psf, pcf, ft, degrees.
"""
from __future__ import annotations

import math

from .common import DesignError, Steps, num

# Table 7.3-1 exposure factor Ce: terrain -> (fully exposed, partially exposed, sheltered)
CE = {
    "B": (0.9, 1.0, 1.2),
    "C": (0.9, 1.0, 1.1),
    "D": (0.8, 0.9, 1.0),
    "above_treeline": (0.7, 0.8, None),      # windswept mountainous areas above the treeline
    "alaska_treeless": (0.7, 0.8, None),     # Alaska, no trees within 2 miles
}
ROOF_EXPOSURE = {"full": 0, "partial": 1, "sheltered": 2}
TERRAIN_LABEL = {"B": "Surface roughness B", "C": "Surface roughness C", "D": "Surface roughness D",
                 "above_treeline": "Above the treeline in windswept mountainous areas",
                 "alaska_treeless": "Alaska, no trees within 2 miles"}

# Table 7.3-2 thermal factor Ct
CT = {
    "standard": (1.0, "All structures except as listed"),
    "cold_ventilated": (1.1, "Kept just above freezing, or cold ventilated roof with R > 25 below the vent space"),
    "unheated": (1.2, "Unheated and open-air structures"),
    "freezer": (1.3, "Freezer building"),
    "greenhouse": (0.85, "Continuously heated greenhouse, roof R < 2"),
}
# Table 7.3-3 thermal factor for heated structures with unventilated roofs: Ct by roof R-value and pg.
CT_R = [20.0, 30.0, 40.0, 50.0]
CT_PG = [10.0, 20.0, 30.0, 40.0, 50.0, 60.0, 70.0]
CT_733 = [
    [1.20, 1.11, 1.05, 1.01, 1.00, 1.00, 1.00],
    [1.20, 1.17, 1.14, 1.13, 1.12, 1.11, 1.10],
    [1.20, 1.19, 1.17, 1.16, 1.16, 1.15, 1.15],
    [1.20, 1.20, 1.19, 1.19, 1.19, 1.18, 1.18],
]
# 7.3.3 upper bound on the low-slope minimum, by risk category (psf)
PM_MAX = {"I": 25.0, "II": 30.0, "III": 35.0, "IV": 40.0}
ROS_SURCHARGE = 8.0          # 7.10 rain-on-snow surcharge, psf
WINDWARD_FACTOR = 0.75       # 7.7.1, 7.8 windward drift height as a fraction of hd
WINDWARD_RUN = 8.0           # 7.7.1 windward drift width = 8 x drift height (see notes; verify)
ASD = 0.7                    # 2.4.1


def _lin(x, xs, ys):
    if x <= xs[0]:
        return ys[0]
    if x >= xs[-1]:
        return ys[-1]
    for i in range(len(xs) - 1):
        if x <= xs[i + 1]:
            return ys[i] + (ys[i + 1] - ys[i]) * (x - xs[i]) / (xs[i + 1] - xs[i])
    return ys[-1]


def ct_unventilated(R, pg):
    """Table 7.3-3 with linear interpolation in both directions; R > 50 gives 1.2."""
    if R > 50:
        return 1.2
    col = [_lin(pg, CT_PG, row) for row in CT_733]
    return _lin(R, CT_R, col)


def density(pg):
    """Snow density, Eq. 7.7-1: 0.13 pg + 14, not more than 30 pcf."""
    return min(0.13 * pg + 14.0, 30.0)


def slope_factor(theta, Ct, slippery=False):
    """Cs from Fig. 7.4-1: 1.0 up to a threshold slope, then linear to zero at 70 degrees."""
    if Ct <= 1.1 + 1e-9:
        t0 = 5.0 if slippery else 30.0            # Fig. 7.4-1(a)
    elif Ct < 1.2 - 1e-9:
        t0 = 10.0 if slippery else 37.5           # Fig. 7.4-1(b)
    else:
        t0 = 15.0 if slippery else 45.0           # Fig. 7.4-1(c)
    if theta <= t0:
        return 1.0
    return max(0.0, 1.0 - (theta - t0) / (70.0 - t0))


def drift_height(pg, lu, W2, gamma=None):
    """Drift height hd, Eq. 7.6-1: 1.5 sqrt(pg^0.74 lu^0.70 W2^1.7 / gamma), ft."""
    g = density(pg) if gamma is None else gamma
    if pg <= 0 or lu <= 0 or W2 <= 0:
        return 0.0
    return 1.5 * math.sqrt(pg ** 0.74 * lu ** 0.70 * W2 ** 1.7 / g)


def _drift(kind, name, h_obs, hb, gamma, pg, W2, ps, lu_a, lu_b, width, side, st):
    """One drift location. kind: step, parapet or projection. Returns a result dict."""
    lab = {"step": "Roof step", "parapet": "Parapet", "projection": "Roof projection"}[kind]
    st.head(f"{lab}: {name}")
    ref = "7.7.1" if kind == "step" else "7.8"
    hc = h_obs - hb
    out = {"name": name, "type": kind, "h": h_obs, "hb": hb, "hc": max(hc, 0.0), "required": True, "reason": "",
           "cases": [], "governing": None, "hd": 0.0, "w": 0.0, "w_used": 0.0, "pd": 0.0, "pd_end": 0.0,
           "p_peak": ps, "width": width}
    st.add("Clear height hc", hc, "ft", f"{h_obs:g} − hb {hb:.2f}", ref)
    if hc <= 0:
        out.update(required=False, reason="The balanced snow is as deep as the obstruction, so no drift can form.")
        return out
    if kind == "projection" and side is not None and side < 15:
        out.update(required=False, reason=f"The projection side is {side:g} ft long, less than 15 ft, so no drift is required (7.8).")
        return out
    if hc / hb < 0.2:
        st.add("hc / hb", hc / hb, "", "less than 0.2, drift not required", "7.7.1")
        out.update(required=False, reason=f"hc/hb = {hc / hb:.2f} is less than 0.2, so drift loads are not required (7.7.1).")
        return out
    st.add("hc / hb", hc / hb, "", "0.2 or more, drift required", "7.7.1")

    def shape(case, lu, hd_full, windward, cap_note=""):
        """Height limited by hc; leeward width 4hd or 4hd²/hc ≤ 8hc, windward width 8 × height."""
        if windward:
            hgt = min(hd_full, hc)
            w = WINDWARD_RUN * hd_full
            wx = f"{WINDWARD_RUN:g} × {hd_full:.2f}"
        elif hd_full <= hc:
            hgt, w, wx = hd_full, 4 * hd_full, f"4 × {hd_full:.2f}"
        else:
            hgt, w = hc, min(4 * hd_full ** 2 / hc, 8 * hc)
            wx = f"4 × {hd_full:.2f}² / {hc:.2f} ≤ 8 × {hc:.2f}"
        pd = hgt * gamma
        st.add(f"{case} drift height", hgt, "ft", (f"min({hd_full:.2f}, hc {hc:.2f})" if hd_full > hc else f"{hd_full:.2f}") + cap_note, ref)
        st.add(f"{case} drift width w", w, "ft", wx, ref)
        st.add(f"{case} peak surcharge pd", pd, "psf", f"{hgt:.2f} × γ {gamma:.1f}", ref)
        return {"case": case, "lu": lu, "hd_calc": hd_full, "hd": hgt, "w": w, "pd": pd, "capped": hd_full > hc}

    if kind == "step":
        if lu_a > 0:
            hd0 = drift_height(pg, lu_a, W2, gamma)
            st.add("hd, leeward (upper roof fetch)", hd0, "ft", f"1.5 √({pg:g}^0.74 × {lu_a:g}^0.70 × {W2:g}^1.7 / {gamma:.1f})", "Eq. 7.6-1")
            note = ""
            if lu_b > 0 and hd0 > 0.6 * lu_b:
                hd0 = 0.6 * lu_b
                note = f", limited to 0.6 × lower roof length {lu_b:g}"
                st.add("hd, leeward limited", hd0, "ft", f"0.6 × {lu_b:g}", "7.7.1")
            out["cases"].append(shape("Leeward", lu_a, hd0, False, note))
        if lu_b > 0:
            hd0 = drift_height(pg, lu_b, W2, gamma)
            st.add("hd (lower roof fetch)", hd0, "ft", f"1.5 √({pg:g}^0.74 × {lu_b:g}^0.70 × {W2:g}^1.7 / {gamma:.1f})", "Eq. 7.6-1")
            out["cases"].append(shape("Windward", lu_b, WINDWARD_FACTOR * hd0, True, f" = {WINDWARD_FACTOR:g} × {hd0:.2f}"))
    else:
        lu = max(lu_a, lu_b) if kind == "projection" else lu_a
        hd0 = drift_height(pg, lu, W2, gamma)
        st.add("hd", hd0, "ft", f"1.5 √({pg:g}^0.74 × {lu:g}^0.70 × {W2:g}^1.7 / {gamma:.1f})", "Eq. 7.6-1")
        out["cases"].append(shape("Windward", lu, WINDWARD_FACTOR * hd0, True, f" = {WINDWARD_FACTOR:g} × {hd0:.2f}"))
    if not out["cases"]:
        raise DesignError(f"{lab} '{name}': enter the roof length upwind of the drift.")
    gov = max(out["cases"], key=lambda c: (c["pd"], c["w"]))
    w_used = min(gov["w"], width) if width else gov["w"]
    pd_end = gov["pd"] * (1 - w_used / gov["w"]) if gov["w"] > 0 else 0.0
    out.update(governing=gov["case"], hd=gov["hd"], w=gov["w"], w_used=w_used, pd=gov["pd"], pd_end=pd_end,
               p_peak=ps + gov["pd"], load_plf=(gov["pd"] + pd_end) / 2 * w_used)
    if w_used < gov["w"] - 1e-9:
        st.add("Drift truncated at the roof edge", w_used, "ft", f"surcharge {pd_end:.1f} psf at the edge, not reduced to zero", "7.7.1")
    st.add("Peak load at the obstruction", ps + gov["pd"], "psf", f"balanced {ps:.1f} + pd {gov['pd']:.1f}", ref)
    return out


def analyze(model: dict) -> dict:
    risk = str(model.get("risk") or "II").upper()
    if risk not in PM_MAX:
        raise DesignError("Risk category must be I, II, III or IV.")
    pg = num(model.get("pg", 40.0), "Ground snow load pg", 0, 1000, default=40.0)
    W2 = num(model.get("W2", 0.45), "Winter wind parameter W2", 0.05, 1.0, default=0.45)

    terrain = str(model.get("terrain") or "C")
    if terrain not in CE:
        raise DesignError("Unknown terrain category.")
    rexp = str(model.get("roof_exposure") or "partial")
    if rexp not in ROOF_EXPOSURE:
        raise DesignError("Roof exposure must be full, partial or sheltered.")
    Ce = CE[terrain][ROOF_EXPOSURE[rexp]]
    if Ce is None:
        raise DesignError("Table 7.3-1 has no sheltered value for this terrain; choose fully or partially exposed.")
    if model.get("Ce") not in (None, ""):
        Ce = num(model.get("Ce"), "Ce", 0.5, 1.5)

    thermal = str(model.get("thermal") or "standard")
    ct_note = ""
    if thermal == "custom":
        Ct = num(model.get("Ct"), "Ct", 0.8, 1.5)
        ct_note = "entered"
    elif thermal == "unventilated":
        R = num(model.get("R_roof", 30.0), "Roof R-value", 1, 200, default=30.0)
        Ct = round(ct_unventilated(R, pg), 3)
        ct_note = f"Table 7.3-3, R = {R:g}, pg = {pg:g}"
    elif thermal in CT:
        Ct = CT[thermal][0]
        ct_note = CT[thermal][1]
    else:
        raise DesignError("Unknown thermal condition.")

    roof = str(model.get("roof") or "gable")
    if roof not in ("flat", "monoslope", "gable"):
        raise DesignError("Roof must be flat, monoslope or gable.")
    theta = 0.0 if roof == "flat" else num(model.get("slope", 4.76), "Roof slope", 0, 89, default=4.76)
    W = num(model.get("W", 30.0), "Eave to ridge distance W", 1, 2000, default=30.0)
    slippery = bool(model.get("slippery", False))

    st = Steps()
    notes = []
    st.head("Flat roof snow load (7.3)")
    st.add("Ground snow load pg", pg, "psf", f"Risk Category {risk}, strength level", "7.2")
    st.add("Exposure factor Ce", Ce, "", f"{TERRAIN_LABEL[terrain]}, {rexp} exposure", "Table 7.3-1")
    st.add("Thermal factor Ct", Ct, "", ct_note, "Table 7.3-3" if thermal == "unventilated" else "Table 7.3-2")
    pf = 0.7 * Ce * Ct * pg
    st.add("pf", pf, "psf", f"0.7 × {Ce:g} × {Ct:g} × {pg:g}", "Eq. 7.3-1")
    low_slope = theta < 15.0
    pm_max = PM_MAX[risk]
    pm = min(pg, pm_max) if low_slope else 0.0
    if low_slope:
        st.add("Minimum for low-slope roofs pm", pm, "psf", f"pg where pg ≤ {pm_max:g}, otherwise {pm_max:g} (Risk Category {risk})", "7.3.3")

    st.head("Sloped roof snow load (7.4)")
    Cs = slope_factor(theta, Ct, slippery)
    fig = "a" if Ct <= 1.1 + 1e-9 else ("b" if Ct < 1.2 - 1e-9 else "c")
    st.add("Slope factor Cs", Cs, "", f"θ = {theta:.2f}°, {'unobstructed slippery surface' if slippery else 'all other surfaces'}", f"Fig. 7.4-1({fig})")
    ps = Cs * pf
    st.add("ps", ps, "psf", f"{Cs:.3f} × {pf:.2f}", "Eq. 7.4-1")
    gamma = density(pg)
    st.add("Snow density γ", gamma, "pcf", f"0.13 × {pg:g} + 14 ≤ 30", "Eq. 7.7-1")
    hb = ps / gamma if gamma else 0.0
    st.add("Balanced snow depth hb", hb, "ft", f"{ps:.2f} / {gamma:.1f}", "7.7.1")

    # rain-on-snow surcharge, 7.10
    ros = 0.0
    ros_applies = 0 < pg <= pm_max and theta < W / 50.0
    if ros_applies:
        ros = ROS_SURCHARGE
        st.add("Rain-on-snow surcharge", ros, "psf", f"pg ≤ {pm_max:g} and slope {theta:.2f}° < W/50 = {W / 50:.2f}°", "7.10")
    balanced = ps + ros
    design_uniform = max(balanced, pm)
    governs = "minimum pm" if pm > balanced + 1e-9 else ("ps + rain-on-snow" if ros else "ps")
    st.add("Governing uniform roof load", design_uniform, "psf", governs, "7.3.3, 7.4, 7.10")

    # unbalanced load on gable roofs, 7.6.1
    unb = None
    if roof == "gable":
        st.head("Unbalanced load, gable roof (7.6.1)")
        lo, hi = math.degrees(math.atan(0.5 / 12)), math.degrees(math.atan(7.0 / 12))
        if theta < lo - 1e-9 or theta > hi + 1e-9:
            unb = {"required": False, "reason": f"Slope {theta:.2f}° is outside ½ on 12 ({lo:.2f}°) to 7 on 12 ({hi:.2f}°)."}
            st.add("Unbalanced load", "not required", "", unb["reason"], "7.6.1")
        elif W <= 20 and bool(model.get("simple_rafters", True)):
            unb = {"required": True, "case": "simple", "windward": 0.0, "leeward": pg, "surcharge": 0.0, "width": W, "hd": 0.0,
                   "reason": "W ≤ 20 ft with simply supported prismatic members spanning eave to ridge."}
            st.add("Leeward side", pg, "psf", "uniform pg, windward side unloaded (W ≤ 20 ft, simple members)", "7.6.1")
        else:
            S = 1.0 / math.tan(math.radians(theta))
            hd = drift_height(pg, W, W2, gamma)
            sur = hd * gamma / math.sqrt(S)
            wd = min(8.0 * hd * math.sqrt(S) / 3.0, W)
            st.add("Roof slope run for a rise of one, S", S, "", f"1 / tan {theta:.2f}°")
            st.add("hd with lu = W", hd, "ft", f"1.5 √({pg:g}^0.74 × {W:g}^0.70 × {W2:g}^1.7 / {gamma:.1f})", "Eq. 7.6-1")
            st.add("Windward side", 0.3 * ps, "psf", f"0.3 × {ps:.2f}", "7.6.1")
            st.add("Leeward surcharge", sur, "psf", f"hd γ / √S = {hd:.2f} × {gamma:.1f} / √{S:.2f}", "7.6.1")
            st.add("Surcharge width from the ridge", wd, "ft", f"8 hd √S / 3 = 8 × {hd:.2f} × √{S:.2f} / 3" + (" , limited to W" if wd >= W else ""), "7.6.1")
            unb = {"required": True, "case": "general", "windward": 0.3 * ps, "leeward": ps, "surcharge": sur, "width": wd, "hd": hd, "S": S,
                   "leeward_peak": ps + sur, "reason": ""}

    # drifts
    drifts = []
    for k, d in enumerate(model.get("drifts") or []):
        kind = str(d.get("type") or "step")
        if kind not in ("step", "parapet", "projection"):
            raise DesignError(f"Drift {k + 1}: type must be step, parapet or projection.")
        nm = str(d.get("name") or f"Drift {k + 1}")
        h_obs = num(d.get("h"), f"{nm}: height", 0.01, 500)
        lu_a = num(d.get("lu"), f"{nm}: upwind roof length", 0, 5000, default=0.0) if d.get("lu") not in (None, "") else 0.0
        lu_b = num(d.get("lu2"), f"{nm}: second roof length", 0, 5000, default=0.0) if d.get("lu2") not in (None, "") else 0.0
        width = num(d.get("width"), f"{nm}: roof width available", 0.1, 5000) if d.get("width") not in (None, "", 0) else None
        side = num(d.get("side"), f"{nm}: projection side length", 0, 5000) if d.get("side") not in (None, "") else None
        drifts.append(_drift(kind, nm, h_obs, hb, gamma, pg, W2, ps, lu_a, lu_b, width, side, st))

    # sliding snow, 7.9
    sliding = None
    sl = model.get("sliding") or {}
    if sl.get("enabled"):
        st.head("Sliding snow from the upper roof (7.9)")
        Wu = num(sl.get("W", 20.0), "Upper roof eave to ridge distance", 1, 2000, default=20.0)
        su = num(sl.get("slope", 18.43), "Upper roof slope", 0, 89, default=18.43)
        slip_u = bool(sl.get("slippery", False))
        wl = num(sl.get("width", 15.0), "Lower roof width", 0.5, 5000, default=15.0)
        lim = math.degrees(math.atan((0.25 if slip_u else 2.0) / 12))
        if su <= lim + 1e-9:
            sliding = {"required": False, "reason": f"Upper roof slope {su:.2f}° does not exceed {'¼' if slip_u else '2'} on 12 ({lim:.2f}°)."}
            st.add("Sliding snow", "not required", "", sliding["reason"], "7.9")
        else:
            total = 0.4 * pf * Wu
            dist = min(15.0, wl)
            line = total * dist / 15.0
            p_sl = total / 15.0
            st.add("Sliding load per foot of eave", total, "plf", f"0.4 pf W = 0.4 × {pf:.2f} × {Wu:g}", "7.9")
            st.add("Sliding surcharge", p_sl, "psf", f"{total:.0f} / 15 ft, over {dist:g} ft from the upper eave", "7.9")
            if wl < 15:
                st.add("Load on the lower roof", line, "plf", f"reduced in proportion, {total:.0f} × {wl:g}/15", "7.9")
            sliding = {"required": True, "total_plf": total, "p": p_sl, "length": dist, "on_roof_plf": line,
                       "p_total": ps + p_sl, "depth": (ps + p_sl) / gamma, "reason": ""}
            st.add("Balanced plus sliding", ps + p_sl, "psf", f"{ps:.1f} + {p_sl:.1f}; depth {(ps + p_sl) / gamma:.2f} ft", "7.9")

    notes += [
        "ASCE 7-22 ground snow loads are strength-level, reliability-targeted values for the risk category entered. There is no snow importance factor. Use S with a load factor of 1.0 in strength combinations and 0.7S in allowable stress combinations (2.3.1, 2.4.1). ASD values shown are 0.7 times the strength values.",
        "Take pg and the winter wind parameter W2 for the site and risk category from the ASCE 7 Hazard Tool (Fig. 7.2-1, Fig. 7.6-1).",
        f"Slope factor from Fig. 7.4-1({fig}) for Ct = {Ct:g}. Slippery values apply only where the surface is unobstructed and there is space below the eave for the snow to slide off.",
        "The low-slope minimum pm is a separate uniform load case. It is not combined with drift, sliding, unbalanced or partial loads (7.3.3).",
        "Drift, sliding and unbalanced surcharges are added to the balanced load ps without the rain-on-snow surcharge (7.10).",
    ]
    if drifts:
        notes += [
            f"Windward drifts at steps, parapets and projections use {WINDWARD_FACTOR:g} hd and a width of {WINDWARD_RUN:g} times that height, and the height is held to the clear height hc. "
            "The leeward drift at a step uses the upper roof as fetch, is limited to 60% of the lower roof length, and uses w = 4hd, or 4hd²/hc ≤ 8hc where hd exceeds hc (7.7.1). Confirm the windward width rule against 7.7.1 and 7.8.",
            "Where the drift is wider than the roof it is truncated at the far edge, not tapered to zero there. Roof steps report the leeward and windward drifts separately; the one with the larger surcharge is drawn.",
            "Drifts from an adjacent taller structure across a gap (7.7.2), intersecting drifts at corners (7.7.3) and the 2 ft clear gap exemption under raised roof projections (7.8) are not evaluated.",
        ]
    if sliding and sliding.get("required"):
        notes.append("Sliding snow uses the flat roof load pf of this calc for the upper roof. Where the sliding load plus the balanced snow would pile above the upper eave, the excess may be blocked (7.9); that reduction is not taken.")
    if thermal == "unventilated":
        notes.append("Ct from Table 7.3-3 is interpolated linearly for roof R-value and pg. Check the table values against the standard before relying on them.")
    notes.append("Not covered: partial loading of continuous members (7.5), curved, sawtooth, folded plate and barrel vault roofs (7.4.3, 7.6.2, 7.6.3), hip roof unbalanced loads on the hip ends, ice dams at eaves (7.4.4), ponding (7.11) and snow on open-frame equipment (7.13).")

    return {
        "ok": True, "name": str(model.get("name") or "Snow"), "risk": risk, "pg": pg, "W2": W2, "Ce": Ce, "Ct": Ct, "Cs": Cs,
        "roof": roof, "slope": theta, "W": W, "slippery": slippery, "pf": pf, "pm": pm, "pm_max": pm_max, "low_slope": low_slope,
        "ps": ps, "gamma": gamma, "hb": hb, "rain_on_snow": ros, "balanced": balanced, "design_uniform": design_uniform,
        "governs": governs, "design_uniform_asd": ASD * design_uniform, "ps_asd": ASD * ps, "asd_factor": ASD,
        "unbalanced": unb, "drifts": drifts, "sliding": sliding, "checks": [], "limits": [],
        "steps": st.list(), "notes": notes,
    }


def meta():
    return {"terrain": [[k, v] for k, v in TERRAIN_LABEL.items()], "thermal": [[k, f"{v[1]} ({v[0]:g})"] for k, v in CT.items()],
            "pm_max": PM_MAX}
