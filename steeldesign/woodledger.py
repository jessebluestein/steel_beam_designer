"""Wood ledger fastened to a wall, NDS 2018/2024 allowable stress design.

A horizontal ledger carries joists (uniform gravity load, perpendicular to its grain) and, when it
is the diaphragm boundary member, diaphragm shear along its length (parallel to its grain). It is
fastened with bolts to concrete or grouted masonry, with through bolts to a wood rim, or with lag
screws to wood studs or a rim.

Fastener values come from the NDS yield limit equations (Table 12.3.1A) with the reduction terms
of Table 12.3.1B, evaluated at the angle of the resultant: the dowel bearing strength of each wood
member at its own angle to grain is found with the Hankinson formula (NDS 12.3.4, Appendix J).
The functions `dowel_bearing`, `yield_limit` and `LAG` are shared with the flitch beam module.

Units: lb, in, psi. Loads in plf, spacing in inches.

model = {
  "name": "LG-1", "size": "3x10", "grade": "DF-L No.2", "wet": false,
  "wD": 150, "wL": 400, "wLr": 0, "wS": 0,       # gravity on the ledger, plf
  "v": 0, "v_type": "E", "sds": 1.0,             # diaphragm shear along the ledger, plf (strength level W or E)
  "fastener": "bolt" | "lag", "diameter": 0.625, "spacing": 12, "rows": 1, "edge_top": null, "edge_bot": null,
  "support": "concrete" | "masonry" | "studs" | "rim",
  "embed": 6, "Fe_support": 7500,                # concrete / masonry
  "main_species": "DF-L", "main_thickness": 1.5, # wood support (through bolts: thickness of the rim)
  "lag_length": 6                                # lag screws
}
"""
from __future__ import annotations

import math

from . import wood, woodcolumn
from .combos import service_combos
from .common import DesignError, num, check, limit, summarize, Steps, frac

FYB_BOLT = 45000.0          # psi, bending yield strength of bolts (NDS Table 12A footnote)
FE_CONCRETE = 7500.0        # psi, dowel bearing strength of concrete, f'c >= 2500 psi (NDS Table 12E footnote)
BOLT_DIAMETERS = [0.5, 0.625, 0.75, 0.875, 1.0]
# Lag screws (NDS Appendix L, Table L2): root diameter Dr, tapered tip length E, bending yield strength
LAG = {
    0.375: {"Dr": 0.265, "E": 0.21875, "Fyb": 45000.0},
    0.5: {"Dr": 0.371, "E": 0.3125, "Fyb": 45000.0},
    0.625: {"Dr": 0.471, "E": 0.40625, "Fyb": 45000.0},
    0.75: {"Dr": 0.579, "E": 0.5, "Fyb": 45000.0},
}
SUPPORTS = {"concrete": "Concrete", "masonry": "Grouted masonry", "studs": "Wood studs", "rim": "Wood rim or beam"}
THICK = {2: 1.5, 3: 2.5, 4: 3.5}
SIZES = [f"{t}x{n}" for t in (2, 3, 4) for n in (6, 8, 10, 12, 14)]
GRADES = {g: v for g, v in woodcolumn.SAWN.items() if not v.get("stud")}
CD = wood.CD


# ------------------------------------------------------------------ NDS dowel connections
def dowel_bearing(G, D, theta=0.0):
    """Dowel bearing strength (psi) of wood with specific gravity G for a dowel of diameter D (in),
    load at theta degrees to the grain. NDS Table 12.3.3: Fe∥ = 11200·G, Fe⊥ = 6100·G^1.45/√D for
    D >= 1/4 in; Hankinson formula for other angles (NDS Eq. 12.3-11 form, Appendix J)."""
    if D < 0.25:
        return 16600.0 * G ** 1.84
    par = 11200.0 * G
    perp = 6100.0 * G ** 1.45 / math.sqrt(D)
    t = math.radians(theta)
    return par * perp / (par * math.sin(t) ** 2 + perp * math.cos(t) ** 2)


def _reduction(D, theta):
    """Rd of NDS Table 12.3.1B for the three groups of yield modes. theta: largest angle of load to
    grain of any member (degrees)."""
    if D >= 0.25:
        k = 1.0 + 0.25 * theta / 90.0
        return {"I": 4.0 * k, "II": 3.6 * k, "III": 3.2 * k}
    kd = 2.2 if D <= 0.17 else 10.0 * D + 0.5
    return {"I": kd, "II": kd, "III": kd}


def yield_limit(D, Fyb, lm, ls, Fem, Fes, theta=0.0, double=False):
    """Reference lateral design value Z (lb) of one dowel, NDS Table 12.3.1A.

    D dowel diameter in the shear plane (root diameter for lag screws), Fyb dowel bending yield
    strength, lm / ls dowel bearing lengths in the main and side member, Fem / Fes their dowel
    bearing strengths, theta the largest angle of load to grain of any wood member (sets Rd).
    double=True: three members in double shear (two equal side members).
    Returns {"Z", "mode", "modes": {mode: Z}, "Re", "Rt"}."""
    if min(D, Fyb, lm, ls, Fem, Fes) <= 0:
        raise DesignError("Dowel connection: diameter, bearing lengths and strengths must be positive.")
    Re, Rt = Fem / Fes, lm / ls
    Rd = _reduction(D, theta)
    k1 = (math.sqrt(Re + 2 * Re ** 2 * (1 + Rt + Rt ** 2) + Rt ** 2 * Re ** 3) - Re * (1 + Rt)) / (1 + Re)
    k2 = -1 + math.sqrt(2 * (1 + Re) + 2 * Fyb * (1 + 2 * Re) * D ** 2 / (3 * Fem * lm ** 2))
    k3 = -1 + math.sqrt(2 * (1 + Re) / Re + 2 * Fyb * (2 + Re) * D ** 2 / (3 * Fem * ls ** 2))
    iv = D ** 2 / Rd["III"] * math.sqrt(2 * Fem * Fyb / (3 * (1 + Re)))
    if double:
        modes = {
            "Im": D * lm * Fem / Rd["I"],                              # Eq. 12.3-7
            "Is": 2 * D * ls * Fes / Rd["I"],                          # Eq. 12.3-8
            "IIIs": 2 * k3 * D * ls * Fem / ((2 + Re) * Rd["III"]),    # Eq. 12.3-9
            "IV": 2 * iv,                                              # Eq. 12.3-10
        }
    else:
        modes = {
            "Im": D * lm * Fem / Rd["I"],                              # Eq. 12.3-1
            "Is": D * ls * Fes / Rd["I"],                              # Eq. 12.3-2
            "II": k1 * D * ls * Fes / Rd["II"],                        # Eq. 12.3-3
            "IIIm": k2 * D * lm * Fem / ((1 + 2 * Re) * Rd["III"]),    # Eq. 12.3-4
            "IIIs": k3 * D * ls * Fem / ((2 + Re) * Rd["III"]),        # Eq. 12.3-5
            "IV": iv,                                                  # Eq. 12.3-6
        }
    mode = min(modes, key=modes.get)
    return {"Z": modes[mode], "mode": mode, "modes": modes, "Re": Re, "Rt": Rt}


def hankinson(Zpar, Zperp, theta):
    """Value at theta degrees to grain from the parallel and perpendicular values (NDS Appendix J)."""
    t = math.radians(theta)
    return Zpar * Zperp / (Zpar * math.sin(t) ** 2 + Zperp * math.cos(t) ** 2)


# ------------------------------------------------------------------ ledger
def _config(m, t):
    """Fastener and support data that does not depend on the load direction."""
    kind = m.get("fastener") or "bolt"
    if kind not in ("bolt", "lag"):
        raise DesignError("Fastener must be 'bolt' or 'lag'.")
    support = m.get("support") or ("concrete" if kind == "bolt" else "studs")
    if support not in SUPPORTS:
        raise DesignError("Support must be concrete, masonry, studs or rim.")
    D = num(m.get("diameter"), "Fastener diameter", 0.25, 1.0, default=0.625 if kind == "bolt" else 0.5)
    cfg = {"kind": kind, "support": support, "D": D, "ls": t}
    if kind == "lag":
        if support in ("concrete", "masonry"):
            raise DesignError("Lag screws need a wood support (studs or rim); use bolts into concrete or masonry.")
        key = min(LAG, key=lambda d: abs(d - D))
        if abs(key - D) > 1e-6:
            raise DesignError("Lag screw diameter must be 3/8, 1/2, 5/8 or 3/4 in.")
        length = num(m.get("lag_length"), "Lag screw length", 2, 16, default=6)
        p = length - t - LAG[key]["E"]
        if p <= 0:
            raise DesignError("The lag screw is too short to reach the support.")
        cfg.update(Dr=LAG[key]["Dr"], Fyb=LAG[key]["Fyb"], lm=p, length=length, tip=LAG[key]["E"])
    else:
        if all(abs(b - D) > 1e-6 for b in BOLT_DIAMETERS):
            raise DesignError("Bolt diameter must be 1/2, 5/8, 3/4, 7/8 or 1 in.")
        cfg.update(Dr=D, Fyb=FYB_BOLT)
        if support in ("concrete", "masonry"):
            cfg["lm"] = num(m.get("embed"), "Embedment", 2, 24, default=6)
            cfg["Fem"] = num(m.get("Fe_support"), "Dowel bearing strength of the support", 1000, 20000, default=FE_CONCRETE)
        else:
            cfg["lm"] = num(m.get("main_thickness"), "Thickness of the wood support", 1.5, 16, default=1.5)
    if support in ("studs", "rim"):
        sp = m.get("main_species") or "DF-L"
        if sp not in woodcolumn.PLATE:
            raise DesignError(f"Unknown species '{sp}' for the wood support.")
        cfg.update(main_species=sp, Gm=woodcolumn.PLATE[sp]["G"])
    return cfg


def fastener_value(cfg, G, theta):
    """Reference Z (lb) for a load at theta degrees to the grain of the ledger."""
    D, Dr = cfg["D"], cfg["Dr"]
    Fes = dowel_bearing(G, D, theta)
    if cfg["support"] in ("concrete", "masonry"):
        Fem, th_m = cfg["Fem"], 0.0
    else:
        th_m = 90.0 - theta if cfg["support"] == "studs" else theta     # stud grain is vertical
        Fem = dowel_bearing(cfg["Gm"], D, th_m)
    y = yield_limit(Dr, cfg["Fyb"], cfg["lm"], cfg["ls"], Fem, Fes, theta=max(theta, th_m))
    y.update(Fem=Fem, Fes=Fes, theta=theta)
    return y


def analyze(model: dict) -> dict:
    m = model or {}
    steps = Steps()
    size = str(m.get("size") or "3x10").lower().replace(" ", "")
    try:
        tn, dn = (int(v) for v in size.split("x"))
        t, d = THICK[tn], wood.DRESSED[dn]
    except (ValueError, KeyError):
        raise DesignError("Ledger size must be like 2x8, 3x10 or 4x12.")
    grade = m.get("grade") or "DF-L No.2"
    if grade not in GRADES:
        raise DesignError(f"Unknown ledger grade '{grade}'.")
    ref = GRADES[grade]
    G = ref["G"]
    wet = bool(m.get("wet", False))
    w = {"D": num(m.get("wD"), "Dead load", 0, 20000, default=150), "L": num(m.get("wL"), "Live load", 0, 20000, default=400),
         "Lr": num(m.get("wLr"), "Roof live load", 0, 20000, default=0), "S": num(m.get("wS"), "Snow load", 0, 20000, default=0)}
    v = num(m.get("v"), "Diaphragm shear", 0, 20000, default=0)
    v_type = m.get("v_type") or "E"
    if v_type not in ("W", "E"):
        raise DesignError("Diaphragm shear type must be W (wind) or E (seismic).")
    sds = num(m.get("sds"), "SDS", 0, 4, default=1.0)
    s = num(m.get("spacing"), "Fastener spacing", 2, 96, default=12)
    rows = int(num(m.get("rows"), "Rows of fasteners", 1, 2, default=1))
    cfg = _config(m, t)
    D = cfg["D"]
    if rows == 1:
        e_top = num(m.get("edge_top"), "Distance from the top edge", 0.5, d - 0.5, default=d / 2)
        e_bot = d - e_top
    else:
        e_top = num(m.get("edge_top"), "Top row: distance from the top edge", 0.5, d - 0.5, default=max(2.0, 4 * D))
        e_bot = num(m.get("edge_bot"), "Bottom row: distance from the bottom edge", 0.5, d - 0.5, default=2.0)
        if e_top + e_bot > d - 1e-6:
            raise DesignError("The two rows overlap: reduce the edge distances.")

    # ---- adjustment factors
    CF = (wood._CF_4 if tn == 4 else wood._CF_2_3)[dn]
    CMb = (0.85 if ref["Fb"] * CF > 1150 else 1.0) if wet else 1.0
    CMv = 0.97 if wet else 1.0
    CMz = 0.7 if wet else 1.0                              # NDS Table 11.3.3, dowels D >= 1/4 in
    A, S = t * d, t * d * d / 6
    steps.head("Ledger and fastener")
    steps.add(f"Ledger {tn}x{dn} {grade}", f"{frac(t)} × {frac(d)}", "in", ref="NDS Supplement Table 4A")
    steps.add("Specific gravity G", G, "", ref="NDS Table 12.3.3A")
    label = (f"{frac(D)} in bolt" if cfg["kind"] == "bolt" else f"{frac(D)} × {frac(cfg['length'])} in lag screw")
    if cfg["kind"] == "lag":
        steps.add("Lag screw root diameter Dr", cfg["Dr"], "in", ref="NDS Table L2")
        steps.add("Penetration in the support p = L − ts − tip", cfg["lm"], "in", expr=f"{cfg['length']:g} − {t:g} − {cfg['tip']:g}",
                  ref="NDS 12.3.5")
    steps.add("Dowel bending yield strength Fyb", cfg["Fyb"], "psi", ref="NDS Table 12A / 12J footnotes")
    steps.add("Fe∥ = 11200·G (ledger)", dowel_bearing(G, D, 0), "psi", ref="NDS Table 12.3.3")
    steps.add("Fe⊥ = 6100·G^1.45/√D (ledger)", dowel_bearing(G, D, 90), "psi", ref="NDS Table 12.3.3")
    if "Fem" in cfg:
        steps.add(f"Dowel bearing strength of the {SUPPORTS[cfg['support']].lower()}", cfg["Fem"], "psi", ref="NDS Table 12E footnote")
    zpar, zperp = fastener_value(cfg, G, 0.0), fastener_value(cfg, G, 90.0)
    for nm, z in (("Z∥ (load along the ledger)", zpar), ("Z⊥ (gravity)", zperp)):
        steps.add(nm, z["Z"], "lb", expr=f"yield mode {z['mode']}; Re = {z['Re']:.3f}, Rt = {z['Rt']:.3f}", ref="NDS Table 12.3.1A")

    # ---- load combinations
    present = {k for k, val in w.items() if val > 0}
    if v > 0:
        present.add(v_type)
    if not present:
        raise DesignError("No load on the ledger.")
    combos = service_combos(present, {"SDS": sds, "rho": 1.0, "seismic_factor": "rho"}, gravity_wind_only=False)
    rowsout, worst, worst_g = [], None, None
    for c in combos:
        f = c["factors"]
        wg = sum(f.get(k, 0.0) * w[k] for k in w)
        vv = abs(f.get(v_type, 0.0)) * v
        cd = max(CD.get(k, 1.0) for k, fac in f.items() if fac != 0)
        r = math.hypot(wg, vv)
        if r <= 0:
            continue
        theta = math.degrees(math.atan2(wg, vv))             # angle of the resultant to the ledger grain
        z = fastener_value(cfg, G, theta)
        Zp = z["Z"] * cd * CMz
        row = {"combo": c["name"], "ref": c["ref"], "wg": wg, "v": vv, "CD": cd, "theta": theta, "Z": z["Z"], "Zp": Zp,
               "mode": z["mode"], "P": r * s / 12, "ratio": r * s / 12 / Zp, "s_max": Zp / r * 12}
        rowsout.append(row)
        if worst is None or row["ratio"] > worst["ratio"]:
            worst = row
        g = {"combo": c["name"], "wg": wg, "CD": cd, "q": wg / cd}
        if wg > 0 and (worst_g is None or g["q"] > worst_g["q"]):
            worst_g = g
    steps.head("Fasteners")
    steps.add(f"Governing combination ({worst['combo']})", f"{worst['wg']:.0f} gravity, {worst['v']:.0f} shear", "plf",
              ref=f"ASCE 7-22 {worst['ref']}")
    steps.add("Resultant per fastener", worst["P"], "lb", expr=f"√(w² + v²)·s = {math.hypot(worst['wg'], worst['v']):.0f} × {s:g}/12")
    steps.add("Angle of the resultant to the ledger grain θ", worst["theta"], "°")
    steps.add("Zθ, yield limit equations with Feθ (Hankinson)", worst["Z"], "lb", expr=f"yield mode {worst['mode']}", ref="NDS 12.3.4, Table 12.3.1A")
    steps.add("Z' = Zθ·CD·CM", worst["Zp"], "lb", expr=f"CD = {worst['CD']:g}, CM = {CMz:g}, Cg = CΔ = Ct = 1.0", ref="NDS Table 11.3.1")
    s_max = min(r["s_max"] for r in rowsout)
    steps.add("Largest spacing the fasteners allow", s_max, "in")

    checks = [check(f"Fastener resultant ({worst['combo']})", worst["P"], worst["Zp"], ref="NDS 12.3 (Table 12.3.1A), 12.3.4", unit="lb",
                    note=f"{label}, θ = {worst['theta']:.0f}° to grain, yield mode {worst['mode']}, CD = {worst['CD']:g}")]
    grav = None
    if worst_g:
        cd, wg = worst_g["CD"], worst_g["wg"]
        Fbp = ref["Fb"] * cd * CMb * CF
        Fvp = ref["Fv"] * cd * CMv
        M = wg / 12 * s ** 2 / 8                             # lb-in, simple span between fasteners
        V = wg / 12 * s / 2
        fb, fv = M / S, 1.5 * V / A
        de = e_top                                           # loaded edge is the top edge
        Vr = 2.0 / 3.0 * Fvp * t * de
        steps.head("Ledger between fasteners")
        steps.add(f"Gravity load ({worst_g['combo']})", wg, "plf", expr=f"CD = {cd:g}")
        steps.add("M = w·s²/8", M, "lb-in", expr="simple span between fasteners (conservative)")
        steps.add("fb = M/S", fb, "psi", expr=f"S = {S:.2f} in³")
        steps.add("F'b = Fb·CD·CM·CF", Fbp, "psi", expr=f"{ref['Fb']} × {cd:g} × {CMb:g} × {CF:g}", ref="NDS Table 4.3.1")
        steps.add("V = w·s/2", V, "lb")
        steps.add("F'v = Fv·CD·CM", Fvp, "psi")
        steps.add("Effective depth at the fastener de", de, "in", expr="top (loaded) edge to the nearest fastener", ref="NDS 3.4.3.3")
        steps.add("V'r = (2/3)·F'v·b·de", Vr, "lb", ref="NDS Eq. 3.4-7")
        checks += [
            check("Ledger bending between fasteners", fb, Fbp, ref="NDS 3.3", unit="psi", note=f"{worst_g['combo']}, CD = {cd:g}"),
            check("Ledger shear between fasteners", fv, Fvp, ref="NDS 3.4.2", unit="psi"),
            check("Ledger shear at the fastener (effective depth)", V, Vr, ref="NDS 3.4.3.3, Eq. 3.4-7", unit="lb",
                  note=f"de = {de:.2f} in from the top edge"),
        ]
        s_shear = 2 * Vr / (wg / 12)
        s_max = min(s_max, s_shear, math.sqrt(8 * Fbp * S / (wg / 12)), 2 * Fvp * A / 1.5 / (wg / 12))
        grav = {"combo": worst_g["combo"], "w": wg, "CD": cd, "M": M, "V": V, "fb": fb, "Fbp": Fbp, "fv": fv, "Fvp": Fvp,
                "de": de, "Vr": Vr}
    checks.insert(1, check("Fastener spacing", s, s_max, ref="NDS 12.3, 3.4.3.3", unit="in",
                           note="provided spacing against the largest spacing that passes every check"))

    limits = [
        limit("Loaded (top) edge distance ≥ 4D", e_top, 4 * D, ref="NDS Table 12.5.1C", unit="in"),
        limit("Unloaded (bottom) edge distance ≥ 1.5D", e_bot, 1.5 * D, ref="NDS Table 12.5.1C", unit="in"),
        limit("Spacing along the ledger ≥ 4D", s, 4 * D, ref="NDS Table 12.5.1B", unit="in"),
    ]
    if cfg["kind"] == "lag":
        limits.append(limit("Lag screw penetration ≥ 4D", cfg["lm"], 4 * D, ref="NDS 12.1.4.6", unit="in"))
    sm = summarize(checks)
    ok = sm["ok"] and all(x["ok"] for x in limits)
    seismic = v > 0 and v_type == "E"
    notes = [
        "Fastener values are the NDS yield limit equations (Table 12.3.1A) for single shear with the ledger as the side member; "
        "the dowel bearing strength of each wood member is taken at its own angle to grain by the Hankinson formula (NDS 12.3.4).",
        f"Load duration factor CD from the shortest-duration load in each ASCE 7-22 Section 2.4 combination; "
        f"diaphragm shear is entered at strength level and taken as {'0.7E' if v_type == 'E' else '0.6W'}."
        if v > 0 else "Load duration factor CD from the shortest-duration load in each ASCE 7-22 Section 2.4 combination.",
        "Group action Cg and geometry factor CΔ are taken as 1.0: provide the end distances and spacings of NDS 12.5.1 "
        "(7D end distance for full value parallel to grain in softwoods).",
        "Wet service: CM = 0.7 on the fasteners and the Table 4A wet service factors on the ledger." if wet
        else "Dry service, normal temperature (CM = Ct = 1.0).",
        "Ledger bending and shear use a simple span between fasteners under the gravity load only; shear at the fastener uses the "
        "effective depth from the loaded (top) edge to the nearest fastener (NDS 3.4.3.3), so a row close to the top edge governs.",
        "Wood ledgers must not be used in cross-grain bending or cross-grain tension to anchor a concrete or masonry wall "
        "out of plane (ASCE 7-22 12.11.2.2.3): provide separate wall anchors and continuous ties. "
        + ("This ledger carries seismic diaphragm shear, so check that the wall anchorage is independent of it." if seismic else ""),
        "Not checked: the anchor in the concrete or masonry (ACI 318 Chapter 17 / TMS 402), the wall or studs themselves, "
        "joist hangers and their fasteners, eccentricity of face-mounted hangers, and any gap or sheathing between the ledger and the support.",
    ]
    if cfg["support"] == "masonry":
        notes.append("NDS Table 12E gives the 7500 psi dowel bearing strength for concrete; using it for grouted masonry is an "
                     "assumption of this calculation. Place the bolts in grouted cells and check them by TMS 402.")
    if cfg["support"] in ("concrete", "masonry") and wet is False:
        notes.append("Wood in contact with concrete or masonry is normally preservative treated; incising factors are not applied.")
    if cfg["kind"] == "lag":
        notes.append("Lag screws: root diameter in the yield equations, nominal diameter for the dowel bearing strength, "
                     "tapered tip excluded from the penetration. Lead holes per NDS 12.1.4.")
    return {
        "ok": bool(ok), "max_dcr": sm["max_dcr"], "governing": sm["governing"], "checks": checks, "limits": limits,
        "steps": steps.list(), "notes": [n.strip() for n in notes],
        "ledger": {"size": f"{tn}x{dn}", "grade": grade, "t": t, "d": d, "G": G, "CF": CF, "A": A, "S": S},
        "fastener": {"kind": cfg["kind"], "label": label, "D": D, "Dr": cfg["Dr"], "Fyb": cfg["Fyb"], "lm": cfg["lm"], "ls": t,
                     "support": cfg["support"], "support_label": SUPPORTS[cfg["support"]], "spacing": s, "rows": rows,
                     "edge_top": e_top, "edge_bot": e_bot, "Z_par": zpar["Z"], "Z_perp": zperp["Z"],
                     "mode_par": zpar["mode"], "mode_perp": zperp["mode"], "CM": CMz},
        "governing_combo": worst, "combos": rowsout, "gravity": grav, "s_max": s_max,
        "per_fastener": {"gravity": worst["wg"] * s / 12, "shear": worst["v"] * s / 12, "resultant": worst["P"]},
    }
