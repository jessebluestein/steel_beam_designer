"""Single-plate (shear tab) connection, conventional configuration.

AISC Manual 16th Ed. Part 10 ("Single-Plate Connections") with AISC 360-22 Chapter J.
Units: kip, inch, ksi.

model = {
  "beam": "W16x26", "beam_grade": null,
  "Ru": 40,                      # factored end reaction (kip)
  "n": 4, "s": 3, "db": 0.75, "bolt": "A325", "threads": "N", "holes": "SSL",
  "tp": 0.375, "plate_grade": "A36", "Lev": 1.5, "Leh": 1.5, "a": 3.0,
  "Leh_beam": 1.75,              # beam end to bolt line (in)
  "w": 0.25, "FEXX": 70,         # fillet weld each side of plate
  "cope_top": 0, "cope_depth": 0, "Lev_beam": null,  # top cope length / depth (in)
  "support": "column flange"
}
"""
from __future__ import annotations

import math

from .. import materials
from ..common import DesignError, num, check, limit, summarize, Steps, frac
from ..members import Member
from . import bolts as B
from .welds import fillet_strength, min_fillet


def _block_shear(Agv, Anv, Ant, Fy, Fu, Ubs=1.0):
    """phi*Rn for block shear, Eq. J4-5."""
    rn = min(0.6 * Fu * Anv + Ubs * Fu * Ant, 0.6 * Fy * Agv + Ubs * Fu * Ant)
    return 0.75 * rn


def beam_web_checks(beam, Ru, n, s, dh, Lev_b, Leh_b, cope_c, cope_dc, setback, steps):
    """Supported-beam web checks at a bolted end connection: shear (uncoped) or, for a
    top-coped beam, shear yielding and rupture, block shear and cope flexure (Manual Part 9)."""
    checks = []
    bs = beam.s
    tw, d = bs["tw"], bs["d"]
    dn = dh + 1 / 16                      # hole width for net area (B4.3b)
    vb = beam.shear("x")
    steps.head("Beam web")
    if cope_dc > 0:
        # coped beam: net section shear and block shear at the web
        ho = d - cope_dc
        Agv_w = ho * tw
        Anv_w = (Lev_b + (n - 1) * s - (n - 0.5) * dn) * tw
        sy_w = 1.0 * 0.6 * beam.Fy * Agv_w
        checks.append(check("Beam web shear yielding at cope", Ru, sy_w, ref="AISC 360-22 J4.2", unit="kip"))
        Agv_bw = (Lev_b + (n - 1) * s) * tw
        Ant_bw = (Leh_b - dn / 2) * tw
        bsw = _block_shear(Agv_bw, Anv_w, Ant_bw, beam.Fy, beam.Fu)
        checks.append(check("Beam web block shear (coped)", Ru, bsw, ref="AISC 360-22 J4.3", unit="kip"))
        steps.add("Beam web block shear φRn", bsw, "kip", ref="Eq. J4-5")
        # net section shear rupture through the bolt line at the cope
        Anv_net = (ho - n * dn) * tw
        sr_w = 0.75 * 0.6 * beam.Fu * Anv_net
        steps.add("Web net shear rupture φ0.6Fu·(ho − n(dh + 1/16))·tw", sr_w, "kip", ref="Eq. J4-4")
        checks.append(check("Beam web shear rupture at cope", Ru, sr_w, ref="AISC 360-22 J4.2(b)", unit="kip"))
        if cope_c > 0:
            # remaining tee (bottom flange + web) at the cope face
            tf_b, bf_b = bs["tf"], bs["bf"]
            hw = ho - tf_b
            A_t = bf_b * tf_b + hw * tw
            yb = (bf_b * tf_b * tf_b / 2 + hw * tw * (tf_b + hw / 2)) / A_t      # from bottom
            I_t = (bf_b * tf_b ** 3 / 12 + bf_b * tf_b * (yb - tf_b / 2) ** 2
                   + tw * hw ** 3 / 12 + hw * tw * (tf_b + hw / 2 - yb) ** 2)
            Snet = I_t / (ho - yb)                                               # to the cut (top) edge
            setback = num(setback, "Beam setback", 0, 2, default=0.5)
            e_c = cope_c + setback
            # local web buckling of a beam coped at the top flange (Manual Part 9, Cheng et al.)
            f = 2 * cope_c / d if cope_c / d <= 1.0 else 1 + cope_c / d
            k = 2.2 * (ho / cope_c) ** 1.65 if cope_c / ho <= 1.0 else 2.2 * ho / cope_c
            Fcr_fk = min(26210 * (tw / ho) ** 2 * f * k, beam.Fy)
            # later Manual editions: Fcr = Fy·Q with λ = ho√Fy / (10tw√(475 + 280(ho/c)²));
            # the lower of the two is used
            lam = ho * math.sqrt(beam.Fy) / (10 * tw * math.sqrt(475 + 280 * (ho / cope_c) ** 2))
            Q = 1.0 if lam <= 0.7 else (1.34 - 0.486 * lam if lam <= 1.41 else 1.30 / lam ** 2)
            Fcr = min(Fcr_fk, beam.Fy * Q)
            # plastic modulus of the tee about its plastic neutral axis (for rupture)
            half = A_t / 2
            if bf_b * tf_b >= half:
                yp = half / bf_b
                Znet = bf_b * yp ** 2 / 2 + bf_b * (tf_b - yp) ** 2 / 2 + hw * tw * (tf_b - yp + hw / 2)
            else:
                yp = tf_b + (half - bf_b * tf_b) / tw
                Znet = (bf_b * tf_b * (yp - tf_b / 2) + tw * (yp - tf_b) ** 2 / 2
                        + tw * (ho - yp) ** 2 / 2)
            phiMn_c = 0.90 * Fcr * Snet
            phiMn_r = 0.75 * beam.Fu * Znet
            steps.head("Coped beam flexure (Manual Part 9)")
            steps.add("Snet (tee at cope)", Snet, "in³")
            steps.add("e = c + setback", e_c, "in")
            steps.add("f, k", f"{f:.3f}, {k:.3f}")
            steps.add("Fcr (f–k) = 26,210(tw/ho)²·f·k ≤ Fy", Fcr_fk, "ksi")
            steps.add("Fcr (Q) = Fy·Q, λ = " + f"{lam:.3f}", beam.Fy * Q, "ksi")
            steps.add("Znet (tee, plastic)", Znet, "in³")
            steps.add("φMn = 0.90·Fcr·Snet", phiMn_c, "kip-in")
            checks.append(check("Coped web local buckling / yielding", Ru * e_c, phiMn_c,
                                ref="Manual Part 9", unit="kip-in"))
            checks.append(check("Coped section flexural rupture", Ru * e_c, phiMn_r,
                                ref="Manual Part 9", unit="kip-in"))
            if cope_c > 2 * d or cope_dc > d / 2:
                checks.append(limit("Cope within c ≤ 2d and dc ≤ d/2 (buckling method range)",
                                    0, 1, ref="Manual Part 9", note="Outside the range of the method; "
                                    "use a stiffened or reinforced cope."))
    else:
        checks.append(check("Beam web shear", Ru, vb["phiVn"], ref=f"AISC 360-22 {vb['eq']}", unit="kip"))
        steps.add("Beam φVn", vb["phiVn"], "kip", ref=f"Eq. {vb['eq']}")

    return checks


def analyze(model: dict) -> dict:
    steps = Steps()
    beam = Member(model.get("beam") or "W16x26", model.get("beam_grade"))
    if beam.family not in ("W", "M", "S", "HP", "C", "MC"):
        raise DesignError("The supported beam must be an I-shape or channel.")
    Ru = num(model.get("Ru"), "Ru", 0, 2000)
    n = int(num(model.get("n"), "Number of bolts", 2, 12, default=3))
    s = num(model.get("s"), "Bolt spacing", 2, 6, default=3)
    db = num(model.get("db"), "Bolt diameter", 0.5, 1.25, default=0.75)
    grade = model.get("bolt") or "A325"
    threads = model.get("threads") or "N"
    holes = model.get("holes") or "SSL"
    tp = num(model.get("tp"), "Plate thickness", 0.1875, 1.5, default=0.375)
    pl = materials.plate(model.get("plate_grade") or "A36")
    Lev = num(model.get("Lev"), "Plate vertical edge distance", 0.5, 6, default=1.5)
    Leh = num(model.get("Leh"), "Plate horizontal edge distance", 0.5, 6, default=1.5)
    a = num(model.get("a"), "Weld line to bolt line distance a", 1, 12, default=3.0)
    Leh_b = num(model.get("Leh_beam"), "Beam horizontal edge distance", 0.5, 12, default=1.75)
    w = num(model.get("w"), "Weld size", 0.125, 1.0, default=0.25)
    FEXX = num(model.get("FEXX"), "FEXX", 60, 120, default=70)
    cope_c = num(model.get("cope_top"), "Cope length", 0, 24, default=0)
    cope_dc = num(model.get("cope_depth"), "Cope depth", 0, 12, default=0)

    bs = beam.s
    tw, d = bs["tw"], bs["d"]
    dh = B.hole_dia(db, "STD")             # across load (vertical) direction
    dh_v = dh                               # SSL slots horizontal: vertical dimension is std
    dn_v = dh_v + 1 / 16                    # hole width for net area (B4.3b)
    L = (n - 1) * s + 2 * Lev               # plate length
    T = d - 2 * bs["kdes"]
    checks = []
    steps.head("Geometry")
    steps.add("Plate length L = (n-1)s + 2Lev", L, "in")
    steps.add("Hole diameter (vertical)", dh, "in", ref="Table J3.3")

    # ---- conventional configuration limits (Manual Part 10)
    checks.append(limit("Distance a, weld line to bolt line", a, 3.5, ref="Manual Part 10, conventional", unit="in", kind="max"))
    checks.append(limit("Plate horizontal edge distance Leh ≥ 2db", Leh, 2 * db, ref="Manual Part 10, conventional", unit="in"))
    checks.append(limit("Beam horizontal edge distance ≥ 2db", Leh_b, 2 * db, ref="Manual Part 10, conventional", unit="in"))
    checks.append(limit("Vertical edge distance (Table J3.4)", Lev, B.min_edge(db), ref="AISC 360-22 Table J3.4", unit="in"))
    checks.append(limit("Bolt spacing ≥ 2-2/3 db", s, 2.667 * db, ref="AISC 360-22 J3.3", unit="in"))
    checks.append(limit("Plate fits within beam T", L, T if cope_dc == 0 else T - cope_dc + bs["kdes"],
                        ref="Manual Part 10", unit="in", kind="max",
                        note="Plate length should fit between the beam fillets."))
    tmax = db / 2 + 1 / 16
    if n <= 5 or holes == "SSL":
        ok_t = tp <= tmax + 1e-9 or tw <= tmax + 1e-9
        checks.append({"name": "tp or tw ≤ db/2 + 1/16", "demand": round(min(tp, tw), 4), "capacity": round(tmax, 4),
                       "unit": "in", "dcr": None, "ok": ok_t, "ref": "Manual Part 10, conventional", "note": "",
                       "kind": "max"})
    else:
        ok_t = tp <= tmax + 1e-9 and tw <= tmax + 1e-9
        checks.append({"name": "tp and tw ≤ db/2 + 1/16 (n > 5, STD holes)", "demand": round(max(tp, tw), 4),
                       "capacity": round(tmax, 4), "unit": "in", "dcr": None, "ok": ok_t,
                       "ref": "Manual Part 10, conventional", "note": "", "kind": "max"})

    # ---- bolt group with eccentricity (Manual Table 10-9 conventional)
    if model.get("e_bolts") not in (None, ""):
        e = num(model.get("e_bolts"), "Bolt group eccentricity", 0, 24)
        e_note = "user-entered eccentricity"
    elif holes == "STD" and n >= 6:
        e = a
        e_note = "e = a (STD holes, n = 6 to 12)"
    else:
        e = a / 2
        e_note = "e = a/2"
    pts = B.grid(n, 1, s)
    C, _ = B.bolt_group_C(pts, e)
    rn_v = B.shear_strength(db, grade, threads)
    # bearing / tearout on plate and beam web (vertical load)
    lc_edge = Lev - dh / 2
    lc_int = s - dh
    rb_pl_edge, _ = B.bearing_strength(db, tp, pl["Fu"], lc_edge)
    rb_pl_int, _ = B.bearing_strength(db, tp, pl["Fu"], lc_int)
    rb_web_int, _ = B.bearing_strength(db, tw, beam.Fu, lc_int)
    if cope_dc > 0:
        # top bolt tears out toward the cope edge (defaults to the plate edge distance)
        Lev_b = num(model.get("Lev_beam"), "Beam vertical edge distance", 0.5, 24, default=Lev)
    else:
        Lev_b = None
    rb_web_top = B.bearing_strength(db, tw, beam.Fu, (Lev_b - dh / 2) if Lev_b else 99)[0]
    per_bolt = min(rn_v, rb_pl_edge, rb_pl_int, rb_web_int, rb_web_top)
    phiRn_bolts = C * per_bolt
    steps.head("Bolts (Manual Part 7, instantaneous center)")
    steps.add("Eccentricity on bolt group", e, "in", expr=e_note, ref="Manual Table 10-9")
    steps.add("Coefficient C", C, "", ref="IC method")
    steps.add("φrn bolt shear", rn_v, "kip/bolt", ref="Eq. J3-1")
    steps.add("φrn bearing/tearout, plate (edge, interior)", f"{rb_pl_edge:.1f}, {rb_pl_int:.1f}", "kip/bolt", ref="Eq. J3-6")
    steps.add("φrn bearing/tearout, beam web", rb_web_int, "kip/bolt", ref="Eq. J3-6")
    steps.add("φRn = C · min(φrn)", phiRn_bolts, "kip")
    checks.append(check("Bolt shear / bearing (eccentric group)", Ru, phiRn_bolts, ref="AISC 360-22 J3.7, J3.11; Manual Part 7", unit="kip"))

    # ---- plate
    Agv = L * tp
    Anv = (L - n * dn_v) * tp
    sy = 1.00 * 0.6 * pl["Fy"] * Agv                                               # J4-3
    sr = 0.75 * 0.6 * pl["Fu"] * Anv                                               # J4-4
    steps.head("Shear plate")
    steps.add("Plate shear yielding φRn = 1.00 · 0.6Fy·L·tp", sy, "kip", ref="Eq. J4-3")
    steps.add("Plate shear rupture φRn = 0.75 · 0.6Fu·Anv", sr, "kip", ref="Eq. J4-4")
    checks.append(check("Plate shear yielding", Ru, sy, ref="AISC 360-22 J4.2(a)", unit="kip"))
    checks.append(check("Plate shear rupture", Ru, sr, ref="AISC 360-22 J4.2(b)", unit="kip"))
    # block shear: vertical shear plane along bolt line, tension plane to plate edge
    Agv_b = (L - Lev) * tp
    Anv_b = (L - Lev - (n - 0.5) * dn_v) * tp
    w_h = B.hole_dia(db, holes) if holes != "SSL" else B.slot_length(db, "SSL")   # hole length along the tension plane
    Ant_b = (Leh - (w_h + 1 / 16) / 2) * tp
    bsp = _block_shear(Agv_b, Anv_b, Ant_b, pl["Fy"], pl["Fu"])
    steps.add("Plate block shear φRn", bsp, "kip", ref="Eq. J4-5")
    checks.append(check("Plate block shear", Ru, bsp, ref="AISC 360-22 J4.3", unit="kip"))
    # flexure of plate at the bolt line (Mu = Ru * a) — Manual Part 10
    Zg = tp * L ** 2 / 4
    ys = [abs((i - (n - 1) / 2) * s) for i in range(n)]
    Znet = Zg - tp * dn_v * sum(ys)
    Mu = Ru * a
    phiMn_y = 0.90 * pl["Fy"] * Zg
    phiMn_r = 0.75 * pl["Fu"] * Znet
    steps.add("Mu = Ru · a", Mu, "kip-in")
    steps.add("Flexural yielding φMn = 0.90 Fy Z", phiMn_y, "kip-in", ref="Manual Part 10")
    steps.add("Flexural rupture φMn = 0.75 Fu Znet", phiMn_r, "kip-in", ref="Manual Eq. 9-4")
    inter = math.sqrt((Ru / sy) ** 2 + (Mu / phiMn_y) ** 2)
    checks.append(check("Plate flexural yielding + shear interaction", inter, 1.0, ref="Manual Eq. 10-5", unit=""))
    checks.append(check("Plate flexural rupture", Mu, phiMn_r, ref="Manual Part 9", unit="kip-in"))

    # ---- weld: 5/8 tp both sides develops the plate (Manual Part 10)
    wreq = 0.625 * tp
    checks.append(limit("Fillet weld ≥ (5/8)tp each side", w, wreq, ref="Manual Part 10, conventional", unit="in"))
    phiRn_w = 2 * fillet_strength(w, FEXX) * L
    steps.head("Weld")
    steps.add("Weld strength 2 · φ(0.6FEXX)(0.707w) · L", phiRn_w, "kip", ref="Eq. J2-4")
    checks.append(check("Fillet welds to support (direct shear)", Ru, phiRn_w, ref="AISC 360-22 J2.4", unit="kip"))
    checks.append(limit("Minimum fillet size (Table J2.4)", w, min_fillet(tp), ref="AISC 360-22 Table J2.4", unit="in"))

    # ---- beam web
    checks += beam_web_checks(beam, Ru, n, s, dh, Lev_b if Lev_b is not None else Lev, Leh_b,
                              cope_c, cope_dc, model.get("setback"), steps)

    sm = summarize(checks)
    notes = [
        "Conventional configuration per AISC Manual Part 10: rotational ductility is provided by the "
        "limits on a, edge distances and plate/web thickness checked above.",
        f"Support ({model.get('support') or 'column flange'}): check support web/flange shear rupture "
        "and local effects separately when it is a thin web.",
    ]
    if holes == "SSL":
        notes.append("Short-slotted holes in the plate, horizontal, with slots perpendicular to the load.")
    return {
        "ok": sm["ok"], "max_dcr": sm["max_dcr"], "governing": sm["governing"],
        "checks": checks, "steps": steps.list(), "notes": notes,
        "geometry": {"L": L, "n": n, "s": s, "Lev": Lev, "Leh": Leh, "a": a, "tp": tp, "w": w,
                     "db": db, "dh": dh, "beam_d": d, "beam_tw": tw, "beam_tf": bs["tf"], "beam_bf": bs["bf"],
                     "Leh_beam": Leh_b, "cope_c": cope_c, "cope_dc": cope_dc, "kdes": bs["kdes"],
                     "tp_frac": frac(tp), "w_frac": frac(w), "db_frac": frac(db)},
        "beam": {"name": beam.name, "grade": beam.grade, "Fy": beam.Fy, "Fu": beam.Fu},
        "plate": pl, "C": C, "e": e,
    }


def design(model: dict, count=5):
    """Fewest bolts, then thinnest plate, that work for the given beam and reaction.
    The fillet weld is set to (5/8)tp rounded up to 1/16 in (Manual Part 10)."""
    out = []
    for n in range(2, 13):
        for tp in (0.25, 0.3125, 0.375, 0.4375, 0.5, 0.5625, 0.625):
            w = max(math.ceil(0.625 * tp * 16 - 1e-9) / 16, 0.1875)
            try:
                r = analyze(dict(model, n=n, tp=tp, w=w))
            except DesignError:
                continue
            if r["ok"]:
                out.append({"n": n, "tp": tp, "w": w, "tp_frac": frac(tp), "w_frac": frac(w),
                            "L": r["geometry"]["L"], "max_dcr": round(r["max_dcr"], 3), "governing": r["governing"]})
                break
        if len(out) >= count:
            break
    return out
