"""Simply supported composite beam (AISC 360-22 Chapter I, LRFD).

A W-shape with headed stud anchors under a concrete slab on formed steel deck (or a
solid slab), carrying uniform floor loads. Checks:

  construction stage  steel alone carries wet concrete + construction live load
                      (F2, deck assumed to brace the top flange unless Lb is given)
  composite flexure   plastic stress distribution, I3.2a (compact web required)
  shear               steel web alone, G2
  studs               Qn per I8.2a (Eq. I8-1), Rg / Rp by deck geometry, detailing I8.2d,
                      deck limits I3.2c, 25 % minimum composite (Commentary I3.2)
  deflection          wet concrete on Is (camber), live and post-composite loads on the
                      lower-bound moment of inertia (Commentary Eq. C-I3-3)

model = {
  "shape": "W21x50", "grade": "A992", "L": 30, "spacing": 10,
  "slab": {"tc": 6.25, "hr": 3, "wr": 6, "pitch": 12, "deck": "perpendicular",
           "fc": 3.0, "wc": 110, "deck_psf": 2.0},
  "studs": {"dia": 0.75, "Fu": 65, "per_rib": 1, "position": "weak", "n": 24, "length": 5},
  "loads": {"sdl": 15, "live": 100, "const_live": 20, "line_dead": 0, "line_live": 0},
  "camber": "auto" | number (in),
  "limits": {"live": 360, "total": 240},
  "Lb_const": 0   (ft; 0 = top flange braced by deck during construction)
}
Units: kip, inch, ksi inside; spans in ft and loads in psf / klf at the edges.
"""
from __future__ import annotations

import math

from . import shapes as shapedb
from .common import E, DesignError, num, check, limit, summarize, Steps, frac
from .members import Member

PHI_B = 0.90
STUD_DIAS = {0.5: "1/2", 0.625: "5/8", 0.75: "3/4", 0.875: "7/8"}

DEFAULT = {
    "name": "CB-1", "shape": "W21x50", "grade": None, "L": 30.0, "spacing": 10.0,
    "slab": {"tc": 6.25, "hr": 3.0, "wr": 6.0, "pitch": 12.0, "deck": "perpendicular",
             "fc": 3.0, "wc": 110.0, "deck_psf": 2.0, "edge": False},
    "studs": {"dia": 0.75, "Fu": 65.0, "per_rib": 1, "position": "weak", "n": 24, "length": 5.0},
    "loads": {"sdl": 15.0, "live": 100.0, "const_live": 20.0, "line_dead": 0.0, "line_live": 0.0},
    "camber": "auto", "limits": {"live": 360, "total": 240}, "Lb_const": 0.0,
}


def _merge(model):
    m = {k: (dict(v) if isinstance(v, dict) else v) for k, v in DEFAULT.items()}
    for k, v in (model or {}).items():
        if isinstance(v, dict) and isinstance(m.get(k), dict):
            m[k].update({kk: vv for kk, vv in v.items() if vv not in (None, "")})
        elif v not in (None, ""):
            m[k] = v
    return m


def stud_strength(dia, Fu, fc, wc, deck, per_rib=1, position="weak", wr=6.0, hr=3.0):
    """Nominal strength of one headed stud anchor, AISC 360-22 Eq. I8-1. Returns dict."""
    Asa = math.pi * dia ** 2 / 4
    Ec = wc ** 1.5 * math.sqrt(fc)                       # ksi, ACI / AISC I2.1b
    if deck == "perpendicular":
        Rg = {1: 1.0, 2: 0.85}.get(int(per_rib), 0.7)
        Rp = 0.75 if position == "strong" else 0.6
        why = (f"deck ⟂ beam, {int(per_rib)} stud(s) per rib; "
               f"{'strong' if position == 'strong' else 'weak'} position (e_mid-ht "
               f"{'≥' if position == 'strong' else '<'} 2 in)")
    elif deck == "parallel":
        Rg = 1.0 if wr / hr >= 1.5 else 0.85
        Rp = 0.75
        why = f"deck ∥ beam, wr/hr = {wr / hr:.2f}"
    else:
        Rg, Rp = 1.0, 0.75
        why = "solid slab or studs welded directly to the beam"
    q_conc = 0.5 * Asa * math.sqrt(fc * Ec)
    q_steel = Rg * Rp * Asa * Fu
    return {"Qn": min(q_conc, q_steel), "Asa": Asa, "Ec": Ec, "Rg": Rg, "Rp": Rp,
            "q_conc": q_conc, "q_steel": q_steel, "why": why,
            "governs": "concrete" if q_conc <= q_steel else "anchor"}


def plastic_moment(s, Fy, b, tc, hr, fc, sumQn):
    """Plastic composite moment (kip-in) for a W-shape, modelled as flanges and web
    (fillets ignored, slightly conservative). Returns dict."""
    As, d, bf, tf, tw = s["A"], s["d"], s["bf"], s["tf"], s["tw"]
    AsFy = As * Fy
    Ac = b * (tc - hr)                                  # concrete above the deck only
    Cc = 0.85 * fc * Ac
    C = min(AsFy, Cc, sumQn)
    a = C / (0.85 * fc * b)
    Y2 = tc - a / 2                                     # top of steel to concrete force
    if C >= AsFy - 1e-9:
        pna, Cs, yc = "in slab", 0.0, 0.0
        Mn = AsFy * (d / 2 + Y2)
        yt = d / 2
    else:
        Cs = (AsFy - C) / 2
        if Cs <= bf * tf * Fy:
            x = Cs / (bf * Fy)
            pna, yc = f"in top flange, {x:.3f} in below top of steel", x / 2
        else:
            x = tf + (Cs - bf * tf * Fy) / (tw * Fy)
            Af = bf * tf
            Aw = (x - tf) * tw
            yc = (Af * tf / 2 + Aw * (tf + (x - tf) / 2)) / (Af + Aw)
            pna = f"in web, {x:.3f} in below top of steel"
        Acs = Cs / Fy
        yt = (As * d / 2 - Acs * yc) / (As - Acs)
        T = AsFy - Cs
        Mn = C * (Y2 + yt) + Cs * (yt - yc)
        assert abs(T - C - Cs) < 1e-6
    return {"Mn": Mn, "C": C, "a": a, "Y2": Y2, "pna": pna, "AsFy": AsFy, "Cc": Cc,
            "Cs": Cs, "yc": yc, "yt": yt, "Ac": Ac,
            "governs": "steel yield (As·Fy)" if C == AsFy else ("concrete crushing (0.85f'c·Ac)" if C == Cc else "studs (ΣQn)")}


def lower_bound_I(s, Fy, C, Y2):
    """Lower-bound moment of inertia, AISC Commentary Eq. C-I3-3 (in^4)."""
    As, d, Is = s["A"], s["d"], s["Ix"]
    d1, d3 = Y2, s["d"] / 2
    Ae = C / Fy
    yena = (As * d3 + Ae * (2 * d3 + d1)) / (As + Ae)
    ILB = Is + As * (yena - d3) ** 2 + Ae * (2 * d3 + d1 - yena) ** 2
    return ILB, yena


def analyze(model: dict) -> dict:
    m = _merge(model)
    steps = Steps()
    mem = Member(m["shape"], m.get("grade"))
    if mem.family not in ("W", "M", "HP", "S"):
        raise DesignError("Composite beams are checked for W, M, S and HP shapes.")
    s, Fy = mem.s, mem.Fy
    L_ft = num(m["L"], "Span", 4, 120)
    sp_ft = num(m["spacing"], "Beam spacing", 1, 60)
    L = L_ft * 12
    sl, st, ld = m["slab"], m["studs"], m["loads"]
    deck = sl.get("deck") or "perpendicular"
    if deck not in ("perpendicular", "parallel", "none"):
        raise DesignError("Deck orientation must be perpendicular, parallel or none.")
    tc = num(sl["tc"], "Total slab thickness", 2.5, 16)
    hr = 0.0 if deck == "none" else num(sl["hr"], "Deck rib height", 0, 6)
    wr = num(sl.get("wr"), "Average rib width", 1, 12, default=6)
    pitch = num(sl.get("pitch"), "Rib spacing", 4, 24, default=12)
    if tc - hr < 2.0 - 1e-9 and deck != "none":
        raise DesignError("Slab thickness above the deck must be at least 2 in (I3.2c).")
    fc = num(sl["fc"], "f'c", 2.5, 10)
    wc = num(sl["wc"], "Concrete unit weight", 90, 155)
    deck_psf = num(sl.get("deck_psf"), "Deck weight", 0, 10, default=2) if deck != "none" else 0.0
    dia = num(st["dia"], "Stud diameter", 0.5, 0.875)
    Fu_s = num(st.get("Fu"), "Stud Fu", 50, 80, default=65)
    per_rib = int(num(st.get("per_rib"), "Studs per rib", 1, 3, default=1))
    n_studs = int(num(st["n"], "Number of studs", 0, 400))
    h_stud = num(st.get("length"), "Stud length after welding", 2, 10, default=hr + 2)
    sdl = num(ld.get("sdl"), "Superimposed dead load", 0, 500, default=0)
    live = num(ld.get("live"), "Live load", 0, 1000, default=0)
    cl = num(ld.get("const_live"), "Construction live load", 0, 200, default=20)
    line_d = num(ld.get("line_dead"), "Extra dead line load", 0, 20, default=0)
    line_l = num(ld.get("line_live"), "Extra live line load", 0, 20, default=0)
    lim_live = num((m.get("limits") or {}).get("live"), "Live deflection limit", 120, 2000, default=360)
    lim_tot = num((m.get("limits") or {}).get("total"), "Total deflection limit", 120, 2000, default=240)
    Lb_c = num(m.get("Lb_const"), "Construction unbraced length", 0, L_ft, default=0) * 12

    # --------------------------------------------------------------- loads
    rib_fill = 0.0 if deck == "none" else (wr / pitch if deck == "perpendicular" else wr / pitch)
    t_avg = tc - hr + hr * rib_fill
    slab_psf = wc * t_avg / 12 + deck_psf
    sw = s["W"] / 1000                                 # klf
    w_slab = slab_psf * sp_ft / 1000
    w_sdl = sdl * sp_ft / 1000 + line_d
    w_live = live * sp_ft / 1000 + line_l
    w_cl = cl * sp_ft / 1000
    steps.head("Loads (per foot of beam)")
    steps.add("Slab average thickness", t_avg, "in", expr=f"tc − hr + hr·wr/pitch" if deck != "none" else "tc")
    steps.add("Slab + deck weight", slab_psf, "psf")
    steps.add("w_slab (wet concrete)", w_slab, "klf")
    steps.add("w_self (beam)", sw, "klf")
    steps.add("w_SDL", w_sdl, "klf")
    steps.add("w_L", w_live, "klf")
    wD = sw + w_slab + w_sdl
    wu = max(1.2 * wD + 1.6 * w_live, 1.4 * wD)
    wu_c = max(1.2 * (sw + w_slab) + 1.6 * w_cl, 1.4 * (sw + w_slab))
    Mu = wu * L_ft ** 2 / 8 * 12                        # kip-in
    Vu = wu * L_ft / 2
    Mu_c = wu_c * L_ft ** 2 / 8 * 12
    steps.add("wu = max(1.2D + 1.6L, 1.4D)", wu, "klf", ref="ASCE 7-22 2.3.1")
    steps.add("Mu = wu·L²/8", Mu / 12, "kip-ft")
    steps.add("Vu = wu·L/2", Vu, "kip")
    steps.add("wu,const = 1.2(D_self + D_slab) + 1.6 L_const", wu_c, "klf", ref="ASCE 37")
    steps.add("Mu,const", Mu_c / 12, "kip-ft")

    checks, details = [], []

    # ----------------------------------------------------- construction stage
    fl = mem.flexure("x", Lb_c, Cb=1.14 if Lb_c >= L - 1e-6 else 1.0)   # 1.14: unbraced simple span, uniform load
    steps.head("Construction stage (steel alone)")
    steps.add("Lb", Lb_c / 12, "ft", expr="deck braces top flange" if Lb_c == 0 else "")
    steps.add("φMn (steel)", fl["phiMn"] / 12, "kip-ft", ref=f"AISC 360-22 Eq. {fl['eq']}")
    checks.append(check("Flexure, construction stage", Mu_c / 12, fl["phiMn"] / 12, ref=f"Eq. {fl['eq']}",
                        unit="kip-ft", eq=fl["eq"]))

    # ------------------------------------------------------- effective width
    b_side = min(L / 8, sp_ft * 12 / 2)
    edge = bool(sl.get("edge"))
    edge_dist = num(sl.get("edge_dist"), "Distance to slab edge", 0, 120, default=6) if edge else None
    b = b_side + (min(L / 8, edge_dist) if edge else b_side)
    steps.head("Composite section")
    steps.add("b_eff = Σ min(L/8, s/2, edge)", b, "in", ref="AISC 360-22 I3.1a")

    # ------------------------------------------------------------------ studs
    q = stud_strength(dia, Fu_s, fc, wc, deck, per_rib, st.get("position") or "weak", wr, hr if hr else 1)
    steps.add("Ec = wc^1.5·√f'c", q["Ec"], "ksi", ref="I2.1b")
    steps.add("Qn = 0.5·Asa·√(f'c·Ec)", q["q_conc"], "kip", ref="Eq. I8-1")
    steps.add(f"Qn ≤ Rg·Rp·Asa·Fu (Rg {q['Rg']}, Rp {q['Rp']})", q["q_steel"], "kip", ref="Eq. I8-1")
    steps.add("Qn per stud", q["Qn"], "kip")
    n_half = n_studs / 2
    sumQn = n_half * q["Qn"]
    steps.add("ΣQn = (N/2)·Qn", sumQn, "kip", expr=f"{n_half:g} × {q['Qn']:.2f}")

    pm = plastic_moment(s, Fy, b, tc, hr, fc, sumQn)
    full = min(pm["AsFy"], pm["Cc"])
    pct = 100 * pm["C"] / full if full else 0
    steps.add("As·Fy", pm["AsFy"], "kip")
    steps.add("0.85·f'c·Ac (above deck)", pm["Cc"], "kip")
    steps.add("C = min(As·Fy, 0.85f'c·Ac, ΣQn)", pm["C"], "kip", expr=pm["governs"])
    steps.add("Composite action", pct, "%")
    steps.add("a = C / (0.85·f'c·b)", pm["a"], "in")
    steps.add("Y2 = tc − a/2", pm["Y2"], "in")
    steps.add("PNA location", pm["pna"])
    phiMn = PHI_B * pm["Mn"]
    steps.add("φMn = 0.90·Mn (composite)", phiMn / 12, "kip-ft", ref="I3.2a(a)")

    htw = s["h/tw"]
    web_lim = 3.76 * math.sqrt(E / Fy)
    checks.append(limit("Web compact for plastic distribution, h/tw", htw, web_lim, kind="max",
                        ref="I3.2a"))
    checks.append(check("Flexure, composite", Mu / 12, phiMn / 12, ref="I3.2a", unit="kip-ft"))

    sh = mem.shear("x")
    checks.append(check("Shear (steel web)", Vu, sh["phiVn"], ref=f"Eq. {sh['eq']}", unit="kip"))

    # -------------------------------------------------------------- detailing
    checks.append(limit("Composite action ≥ 25 %", pct, 25, ref="Commentary I3.2", unit="%"))
    if dia > 2.5 * s["tf"] + 1e-9:
        checks.append(limit("Stud diameter ≤ 2.5·tf (unless over web)", dia, 2.5 * s["tf"], kind="max",
                            ref="I8.1", unit="in"))
    checks.append(limit("Stud length ≥ 4·d_sa", h_stud, 4 * dia, ref="I8.2", unit="in"))
    if deck != "none":
        checks.append(limit("Deck rib height hr ≤ 3 in", hr, 3.0, kind="max", ref="I3.2c(1)", unit="in"))
        checks.append(limit("Average rib width wr ≥ 2 in", wr, 2.0, ref="I3.2c(1)", unit="in"))
        checks.append(limit("Stud diameter ≤ 3/4 in through deck", dia, 0.75, kind="max", ref="I3.2c(1)", unit="in"))
        checks.append(limit("Stud extends ≥ 1-1/2 in above deck", h_stud - hr, 1.5, ref="I3.2c(1)", unit="in"))
        checks.append(limit("Cover over stud ≥ 1/2 in", tc - h_stud, 0.5, ref="I3.2c(1)", unit="in"))
    max_sp = min(8 * tc, 36.0)
    if n_studs > 0:
        if deck == "perpendicular":
            ribs_half = math.floor(L / 2 / pitch)
            need = math.ceil(n_half / per_rib)
            checks.append(limit("Ribs needed per half span", need, ribs_half, kind="max",
                                ref=f"{ribs_half} ribs at {pitch:g} in", unit=""))
            rows = n_studs / per_rib
            spacing = L / rows
            checks.append(limit("Longitudinal stud spacing ≥ 4·d_sa", spacing, 4 * dia, ref="I8.2d", unit="in"))
        else:
            rows = n_studs / per_rib
            spacing = L / rows
            checks.append(limit("Longitudinal stud spacing ≥ 6·d_sa", spacing, 6 * dia, ref="I8.2d", unit="in"))
        checks.append(limit("Stud spacing ≤ min(8·tc, 36 in)", spacing, max_sp, kind="max", ref="I8.2d", unit="in"))
    else:
        spacing = None

    # ------------------------------------------------------------- deflection
    Is = s["Ix"]
    ILB, yena = lower_bound_I(s, Fy, pm["C"], pm["Y2"]) if pm["C"] > 0 else (Is, s["d"] / 2)
    steps.head("Deflection")
    steps.add("Is", Is, "in⁴")
    steps.add("ILB (lower bound)", ILB, "in⁴", ref="Commentary Eq. C-I3-3")

    def defl(w_klf, I):
        return 5 * (w_klf / 12) * L ** 4 / (384 * E * I)

    d_wet = defl(sw + w_slab, Is)
    d_sdl = defl(w_sdl, ILB)
    d_live = defl(w_live, ILB)
    cam_in = m.get("camber", "auto")
    if cam_in in ("auto", None, ""):
        c = 0.8 * defl(w_slab, Is)
        camber = 0.0 if c < 0.75 else math.floor(c * 4) / 4
        cam_note = "80 % of wet concrete deflection, rounded down to 1/4 in; none below 3/4 in"
    else:
        camber = num(cam_in, "Camber", 0, 6)
        cam_note = "specified"
    d_total = d_wet - camber + d_sdl + d_live
    steps.add("Δ wet concrete + beam (Is)", d_wet, "in")
    steps.add("Camber", camber, "in", expr=cam_note)
    steps.add("Δ SDL (ILB)", d_sdl, "in")
    steps.add("Δ live (ILB)", d_live, "in")
    steps.add("Δ total = Δwet − camber + ΔSDL + ΔL", d_total, "in")
    checks.append(check(f"Live load deflection (L/{lim_live:g})", d_live, L / lim_live, ref=f"L/{lim_live:g}", unit="in"))
    checks.append(check(f"Total deflection (L/{lim_tot:g})", d_total, L / lim_tot, ref=f"L/{lim_tot:g}", unit="in"))
    if camber > 0:
        checks.append(limit("Camber ≤ wet concrete deflection", camber, d_wet, kind="max", ref="Practice", unit="in"))

    sm = summarize(checks)
    notes = [
        "Simple span, uniform loads. Deck assumed to brace the top flange in service (composite stage).",
        "Concrete in the deck ribs is ignored in the compression block (conservative).",
        f"Studs: {q['why']}; Qn governed by {q['governs']}.",
        "Live load deflection uses the lower-bound moment of inertia; long-term creep and shrinkage are not included.",
        "Floor vibration (AISC Design Guide 11) is not checked here.",
    ]
    if pct < 50:
        notes.append("Below 50 % composite: consider the ductility and slip provisions of Commentary I3.2d.")
    return {
        "ok": sm["ok"], "max_dcr": sm["max_dcr"], "governing": sm["governing"],
        "checks": checks, "steps": steps.list(), "notes": notes,
        "beam": {"name": mem.name, "grade": mem.grade, "Fy": Fy, "W": s["W"], "d": s["d"], "bf": s["bf"],
                 "tf": s["tf"], "tw": s["tw"], "A": s["A"], "Ix": Is},
        "slab": {"tc": tc, "hr": hr, "wr": wr, "pitch": pitch, "deck": deck, "b": b, "fc": fc, "wc": wc,
                 "slab_psf": slab_psf},
        "studs": {"Qn": q["Qn"], "n": n_studs, "per_rib": per_rib, "sumQn": sumQn, "dia": dia,
                  "dia_frac": STUD_DIAS.get(dia, frac(dia)), "spacing": spacing, "length": h_stud,
                  "Rg": q["Rg"], "Rp": q["Rp"]},
        "composite": {"phiMn": phiMn / 12, "Mn": pm["Mn"] / 12, "C": pm["C"], "a": pm["a"], "Y2": pm["Y2"],
                      "pna": pm["pna"], "pct": pct, "governs": pm["governs"], "ILB": ILB, "yena": yena,
                      "phiMn_steel": fl["phiMn"] / 12},
        "demand": {"wu": wu, "Mu": Mu / 12, "Vu": Vu, "Mu_const": Mu_c / 12, "wD": wD, "wL": w_live},
        "deflection": {"wet": d_wet, "camber": camber, "sdl": d_sdl, "live": d_live, "total": d_total,
                       "lim_live": L / lim_live, "lim_total": L / lim_tot},
        "L": L_ft, "spacing": sp_ft,
    }


def min_studs(model: dict):
    """Smallest even stud count that makes the beam work (None if none does)."""
    m = _merge(model)
    L = float(m["L"]) * 12
    per_rib = int(m["studs"].get("per_rib") or 1)
    pitch = float(m["slab"].get("pitch") or 12)
    if m["slab"].get("deck") == "perpendicular":
        n_max = 2 * per_rib * math.floor(L / 2 / pitch)
    else:
        n_max = int(2 * math.floor(L / 2 / (6 * float(m["studs"].get("dia") or 0.75))))
    best = None
    for n in range(2, n_max + 1, 2):
        trial = dict(m, studs=dict(m["studs"], n=n))
        r = analyze(trial)
        if r["ok"]:
            return n, r
        best = r
    return None, best


def design(model: dict, min_depth=None, max_depth=None, count=6, stud_weight=10.0):
    """Lightest W-shapes with their minimum stud count, ranked by steel weight plus
    `stud_weight` lb per stud (a common rule of thumb for the installed cost of a stud)."""
    m = _merge(model)
    out = []
    L_ft = float(m["L"])
    for s in sorted(shapedb.all_shapes(("W",)), key=lambda s: s["W"]):
        nd = shapedb.nominal_depth(s)
        if min_depth and nd < float(min_depth):
            continue
        if max_depth and nd > float(max_depth):
            continue
        if len(out) >= count and s["W"] * L_ft > sorted(o["cost"] for o in out)[count - 1]:
            break
        try:
            n, r = min_studs(dict(m, shape=s["shape"], grade=None))
        except DesignError:
            continue
        if n is None:
            continue
        out.append({"shape": s["shape"], "W": s["W"], "studs": n, "cost": round(s["W"] * L_ft + stud_weight * n, 1),
                    "max_dcr": round(r["max_dcr"], 3), "governing": r["governing"],
                    "pct": round(r["composite"]["pct"], 1), "camber": r["deflection"]["camber"]})
    out.sort(key=lambda o: o["cost"])
    return out[:count]
