"""ASCE 7-22 wind loads on the Main Wind Force Resisting System of enclosed, partially
enclosed and partially open rigid buildings of all heights: the Directional Procedure
(Chapter 27, Part 1) with velocity pressures from Chapter 26.

Gives velocity pressure by height, external pressure coefficients for walls and roof,
design pressures with both signs of internal pressure, story forces, base shear and
overturning for one wind direction (B = plan dimension normal to the wind, L = parallel).

Input units: ft, mph, psf, degrees. Forces in kip.
"""
from __future__ import annotations

import math

from .common import DesignError, Steps, num

# Table 26.11-1 terrain exposure constants (ASCE 7-22): alpha, zg (ft)
EXPOSURE = {"B": (7.5, 3280.0), "C": (9.8, 2460.0), "D": (11.5, 1935.0)}
# Table 26.13-1 internal pressure coefficients
GCPI = {"enclosed": 0.18, "partially_enclosed": 0.55, "partially_open": 0.18, "open": 0.0}


def kz(z, exposure):
    """Velocity pressure exposure coefficient, Table 26.10-1 (z below 15 ft uses 15 ft)."""
    a, zg = EXPOSURE[exposure]
    z = min(max(z, 15.0), zg)
    return 2.41 * (z / zg) ** (2.0 / a)


def ke(elev):
    """Ground elevation factor, Table 26.9-1 note 2."""
    return math.exp(-0.0000362 * elev)


def _interp(x, pts):
    if x <= pts[0][0]:
        return pts[0][1]
    for (a, ya), (b, yb) in zip(pts, pts[1:]):
        if x <= b:
            return ya + (yb - ya) * (x - a) / (b - a)
    return pts[-1][1]


def leeward_wall_cp(L_over_B):
    """Fig. 27.3-1 wall pressure coefficients, leeward wall."""
    return _interp(L_over_B, [(1.0, -0.5), (2.0, -0.3), (4.0, -0.2)])


# Fig. 27.3-1, wind normal to ridge, θ ≥ 10°: windward roof Cp (two cases) and leeward roof Cp
_ANG = [10, 15, 20, 25, 30, 35, 45, 60]
_WW_NEG = {0.25: [-0.7, -0.5, -0.3, -0.2, -0.2, 0.0, 0.0, 0.0],
           0.5: [-0.9, -0.7, -0.4, -0.3, -0.2, -0.2, 0.0, 0.0],
           1.0: [-1.3, -1.0, -0.7, -0.5, -0.3, -0.2, 0.0, 0.0]}
_WW_POS = {0.25: [-0.18, 0.0, 0.2, 0.3, 0.3, 0.4, 0.4, 0.6],
           0.5: [-0.18, -0.18, 0.0, 0.2, 0.2, 0.3, 0.4, 0.6],
           1.0: [-0.18, -0.18, -0.18, 0.0, 0.2, 0.2, 0.3, 0.6]}
_LW = {0.25: [(10, -0.3), (15, -0.5), (20, -0.6)], 0.5: [(10, -0.5), (15, -0.5), (20, -0.6)],
       1.0: [(10, -0.7), (15, -0.6), (20, -0.6)]}


def _by_hl(hl, fn):
    hl = min(max(hl, 0.25), 1.0)
    keys = [0.25, 0.5, 1.0]
    for a, b in zip(keys, keys[1:]):
        if hl <= b:
            return fn(a) + (fn(b) - fn(a)) * (hl - a) / (b - a)
    return fn(1.0)


def roof_cp_normal(theta, h_over_L):
    """Windward (negative case, positive case) and leeward roof Cp for wind normal to the ridge, θ ≥ 10°."""
    if theta > 60:
        ww = 0.01 * theta
        return ww, ww, -0.6
    t = max(theta, 10.0)
    neg = _by_hl(h_over_L, lambda k: _interp(t, list(zip(_ANG, _WW_NEG[k]))))
    pos = _by_hl(h_over_L, lambda k: _interp(t, list(zip(_ANG, _WW_POS[k]))))
    lw = _by_hl(h_over_L, lambda k: _interp(t, _LW[k]))
    return neg, pos, lw


def roof_cp_parallel(x, h, h_over_L, area_factor=1.0):
    """Roof Cp at distance x from the windward edge: wind parallel to ridge, or θ < 10° (Fig. 27.3-1)."""
    low = -0.9 if x <= h else (-0.5 if x <= 2 * h else -0.3)
    high = -1.3 * area_factor if x <= h / 2 else -0.7
    hl = min(max(h_over_L, 0.5), 1.0)
    return low + (high - low) * (hl - 0.5) / 0.5


def analyze(model: dict) -> dict:
    V = num(model.get("V"), "Basic wind speed V", 60, 300)
    exp = str(model.get("exposure") or "C").upper()
    if exp not in EXPOSURE:
        raise DesignError("Exposure must be B, C or D.")
    Kzt = num(model.get("Kzt", 1.0), "Kzt", 1.0, 5.0, default=1.0)
    Kd = num(model.get("Kd", 0.85), "Kd", 0.5, 1.0, default=0.85)
    elev = num(model.get("elevation", 0.0), "Ground elevation", -500, 15000, default=0.0)
    G = num(model.get("G", 0.85), "Gust effect factor G", 0.5, 2.0, default=0.85)
    encl = model.get("enclosure") or "enclosed"
    if encl not in GCPI:
        raise DesignError("Unknown enclosure classification.")
    gcpi = GCPI[encl]
    B = num(model.get("B"), "Building width normal to wind B", 4, 2000)
    L = num(model.get("L"), "Building length parallel to wind L", 4, 2000)
    he = num(model.get("eave_height"), "Eave height", 4, 1500)
    theta = num(model.get("roof_angle", 0.0), "Roof angle", 0, 80, default=0.0)
    ridge = model.get("ridge") or "normal"        # ridge normal to wind means wind normal to ridge
    roof = model.get("roof") or ("flat" if theta < 0.5 else "gable")
    if roof not in ("flat", "gable", "monoslope"):
        raise DesignError("Roof must be flat, gable or monoslope.")
    run = L / 2 if roof == "gable" else L
    rise = math.tan(math.radians(theta)) * run if (roof != "flat" and ridge == "normal") else 0.0
    if roof != "flat" and ridge == "parallel":
        # ridge parallel to the wind: the gable end is the windward wall; mean height uses the other plan dimension
        rise_other = math.tan(math.radians(theta)) * (B / 2 if roof == "gable" else B)
        h = he + rise_other / 2
    else:
        rise_other = 0.0
        h = he + rise / 2
    if theta <= 10:
        h = he                                           # 26.2: eave height for θ ≤ 10°
    Ke = ke(elev)
    st = Steps()
    st.head("Velocity pressure (26.10)")
    Kh = kz(h, exp)
    qh = 0.00256 * Kh * Kzt * Ke * V ** 2
    st.add("Mean roof height h", h, "ft", ref="26.2")
    st.add("Ke", Ke, "", expr="e^(−0.0000362 zg)", ref="Table 26.9-1")
    st.add("Kh", Kh, "", expr=f"2.41 (h/zg)^(2/α), exposure {exp}", ref="Table 26.10-1")
    st.add("qh", qh, "psf", expr="0.00256 Kz Kzt Ke V²", ref="Eq. 26.10-1")

    # levels
    levels = []
    for k, lv in enumerate(model.get("levels") or []):
        levels.append({"name": str(lv.get("name") or f"Level {k + 1}"), "z": num(lv.get("z"), f"Level {k + 1} height", 0.5, 1500)})
    levels.sort(key=lambda l: l["z"])
    if not levels:
        levels = [{"name": "Roof", "z": he}]
    if levels[-1]["z"] > he + 1e-6:
        raise DesignError("The top level cannot be above the eave height.")
    if abs(levels[-1]["z"] - he) > 1e-6:
        levels.append({"name": "Roof", "z": he})

    st.head("External pressure coefficients (Fig. 27.3-1)")
    cp_lw = leeward_wall_cp(L / B)
    st.add("Cp windward wall", 0.8, "", ref="Fig. 27.3-1")
    st.add("Cp leeward wall", cp_lw, "", expr=f"L/B = {L / B:.2f}", ref="Fig. 27.3-1")
    st.add("Cp side walls", -0.7, "", ref="Fig. 27.3-1")
    hl = h / L
    p_int = qh * Kd * gcpi
    p_lw = qh * Kd * G * cp_lw
    surfaces = []

    def surf(name, q, cp, note=""):
        p = q * Kd * G * cp
        surfaces.append({"surface": name, "q": q, "Cp": cp, "p_ext": p, "p_pos_int": p - p_int, "p_neg_int": p + p_int, "note": note})
        return p

    # wall pressures by height (windward varies with z)
    zs = sorted({15.0, he} | {l["z"] for l in levels} | {z for z in (20, 25, 30, 40, 50, 60, 70, 80, 90, 100, 120, 140, 160, 180, 200, 250, 300, 400, 500) if z < he})
    zs = [z for z in zs if z <= he + 1e-9]
    if not zs or zs[0] > min(15.0, he):
        zs = [min(15.0, he)] + zs
    profile = []
    for z in zs:
        kzv = kz(z, exp)
        qz = 0.00256 * kzv * Kzt * Ke * V ** 2
        pw = qz * Kd * G * 0.8
        profile.append({"z": z, "Kz": kzv, "qz": qz, "p_ww": pw, "p_net": pw - p_lw})
    surf("Windward wall (at h)", qh, 0.8, "qz varies with height; see profile")
    surf("Leeward wall", qh, cp_lw)
    surf("Side walls", qh, -0.7)

    # roof
    roof_h = 0.0       # horizontal force on the roof per ft of width (lb/ft), in the wind direction
    uplift = []
    if roof != "flat" and ridge == "normal" and theta >= 10:
        neg, pos, lw = roof_cp_normal(theta, hl)
        st.add("Cp windward roof", neg, "", expr=f"θ = {theta:g}°, h/L = {hl:.2f} (also {pos:+.2f})", ref="Fig. 27.3-1")
        p1 = surf("Windward roof (case 1)", qh, neg)
        p2 = surf("Windward roof (case 2)", qh, pos)
        if roof == "gable":
            st.add("Cp leeward roof", lw, "", ref="Fig. 27.3-1")
            pl = surf("Leeward roof", qh, lw)
            roof_h = max(p1 - pl, p2 - pl) * rise
            uplift = [(p1 + pl) / 2, (p2 + pl) / 2]
        else:
            # monoslope: envelope of wind toward the low eave and toward the high eave. The wall on the high
            # side is taller than the eave by the rise; that strip is loaded as a wall in each direction.
            st.add("Cp leeward roof", lw, "", expr="wind toward the high eave", ref="Fig. 27.3-1")
            pl = surf("Roof as leeward slope (wind on the high wall)", qh, lw)
            low_ww = (max(p1, p2) - p_lw) * rise
            high_ww = (qh * Kd * G * 0.8 - pl) * rise
            roof_h = max(low_ww, high_ww)
            st.add("Roof and high-wall strip", roof_h, "lb/ft", expr=f"larger of low eave windward {low_ww:.0f} and high eave windward {high_ww:.0f}")
            uplift = [p1, p2, pl]
    else:
        # θ < 10° or wind parallel to ridge: zones by distance from the windward edge
        area_f = 1.0
        zone = B * min(h / 2, L)
        if hl > 0.5:
            area_f = _interp(zone, [(100, 1.0), (250, 0.9), (1000, 0.8)])
        edges = sorted({0.0, min(h / 2, L), min(h, L), min(2 * h, L), L})
        tot = 0.0
        for a, b in zip(edges, edges[1:]):
            if b - a < 1e-9:
                continue
            cp = roof_cp_parallel((a + b) / 2, h, hl, area_f)
            p = surf(f"Roof, {a:.0f}–{b:.0f} ft from windward edge", qh, cp, "alternate Cp = −0.18 also applies")
            tot += p * (b - a)
        uplift = [tot / L]
        if roof == "monoslope" and ridge == "normal" and rise > 0:   # wall strip above the low eave
            roof_h = (qh * Kd * G * 0.8 - p_lw) * rise
    # story forces from wall pressures
    st.head("Story forces")
    lv_z = [l["z"] for l in levels]
    bounds = [0.0] + [(a + b) / 2 for a, b in zip(lv_z, lv_z[1:])] + [he]
    bounds[0] = lv_z[0] / 2          # lower half of the first story goes to the foundation

    def net_wall(z0, z1, n=40):
        """Integral of (pw(z) − p_lw) dz from z0 to z1, lb/ft of width."""
        if z1 <= z0:
            return 0.0
        dz = (z1 - z0) / n
        s = 0.0
        for i in range(n):
            z = z0 + (i + 0.5) * dz
            s += (0.00256 * kz(z, exp) * Kzt * Ke * V ** 2 * Kd * G * 0.8 - p_lw) * dz
        return s

    rows = []
    for i, l in enumerate(levels):
        z0, z1 = bounds[i], bounds[i + 1]
        f = net_wall(z0, z1) * B / 1000.0
        fmin = 16.0 * (z1 - z0) * B / 1000.0
        if i == len(levels) - 1:
            f += roof_h * B / 1000.0
            gable_end = 0.0
            if roof != "flat" and ridge == "parallel":
                # triangular (or monoslope) gable end wall above the eave, windward + leeward
                area = rise_other * B / 2
                gable_end = (qh * Kd * G * 0.8 - p_lw) * area / 1000.0
                f += gable_end
                fmin += 16.0 * area / 1000.0
            fmin += (16.0 if roof == "monoslope" else 8.0) * rise * B / 1000.0
        rows.append({"name": l["name"], "z": l["z"], "trib_from": z0, "trib_to": z1, "F": f, "F_min": fmin, "F_design": max(f, fmin)})
    use_min = sum(r["F_min"] for r in rows) > sum(r["F"] for r in rows)
    for r in rows:
        r["F_design"] = r["F_min"] if use_min else r["F"]
    shear = 0.0
    for r in reversed(rows):
        shear += r["F_design"]
        r["V"] = shear
    Vb = shear
    Mot = sum(r["F_design"] * r["z"] for r in rows)
    ground = net_wall(0.0, bounds[0]) * B / 1000.0
    st.add("Base shear to the lateral system", Vb, "kip", expr="sum of level forces" + (" (minimum 16 psf walls / 8 psf roof governs, 27.1.5)" if use_min else ""), ref="27.3.1")
    notes = [
        "Directional Procedure for rigid buildings (27.3.1): p = q Kd G Cp − qi Kd (GCpi). Internal pressure cancels in the story forces "
        "but applies to each wall and the roof.",
        f"G = {G:g} (rigid building, 26.11.1). Kd = {Kd:g}. Enclosure: {encl.replace('_', ' ')} (GCpi = ±{gcpi:g}).",
        f"Wall pressure on the lower half of the first story ({ground:.2f} kip) goes directly to the foundation and is not in the level forces.",
        "Strength-level wind (ASCE 7-22 maps). Use 0.6W in allowable stress combinations.",
        "Also consider the torsional load cases of Fig. 27.3-8, parapets (27.3.4), roof overhangs, and components and cladding (Chapter 30), which are not computed here.",
        "Flexible buildings (fundamental frequency < 1 Hz) need the gust effect factor Gf of 26.11.5.",
    ]
    if roof != "flat" and ridge == "parallel":
        notes.append("Wind parallel to the ridge: roof Cp by distance from the windward edge; the gable end wall area above the eave is included in the roof level force.")
    return {
        "ok": True, "name": str(model.get("name") or "Wind"), "V": V, "exposure": exp, "Kzt": Kzt, "Kd": Kd, "Ke": Ke, "G": G,
        "GCpi": gcpi, "enclosure": encl, "B": B, "L": L, "h": h, "eave_height": he, "roof": roof, "roof_angle": theta, "ridge": ridge,
        "rise": rise, "Kh": Kh, "qh": qh, "p_int": p_int, "profile": profile, "surfaces": surfaces, "levels": rows[::-1],
        "base_shear": Vb, "base_shear_asd": 0.6 * Vb, "M_ot": Mot, "min_governs": use_min, "roof_uplift": uplift,
        "roof_horizontal": roof_h * B / 1000.0, "steps": st.list(), "notes": notes,
    }
