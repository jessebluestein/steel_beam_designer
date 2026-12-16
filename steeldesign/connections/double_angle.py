"""All-bolted double-angle shear connection (AISC Manual 16th Ed. Part 10) with
AISC 360-22 Chapter J. Units: kip, inch, ksi.

Two angles, one each side of the beam web. The beam-web legs are bolted through the web
(bolts in double shear); the outstanding legs are bolted to the support (2n bolts in
single shear). Following Manual Part 10, the small eccentricity on both bolt groups is
neglected for the usual gages.

model = {
  "beam": "W18x50", "Ru": 60,
  "n": 4, "s": 3, "db": 0.75, "bolt": "A325", "threads": "N",
  "angle": "L4x3-1/2x5/16", "angle_grade": "A36", "osl": "long",   # outstanding leg on support
  "Lev": 1.25,                        # angle end (top/bottom) edge distance
  "g_beam": 2.25, "g_support": 2.5,   # bolt gage from the angle heel, beam-web leg / support leg
  "setback": 0.5,                     # beam end to support face
  "support_t": 0.5, "support_Fu": 65, # thickness and Fu of the supporting flange or web
  "cope_top": 0, "cope_depth": 0, "Lev_beam": null
}
"""
from __future__ import annotations

from .. import shapes
from ..common import DesignError, num, check, limit, summarize, Steps, frac
from ..members import Member
from . import bolts as B
from .shear_tab import _block_shear, beam_web_checks
from .. import materials


def _sum_bearing(n, db, t, Fu, lc_edge, lc_int, cap):
    """Sum over a vertical line of n bolts of min(bolt strength, bearing/tearout), with
    the top bolt at an edge (lc_edge) and the rest interior (lc_int)."""
    e, _ = B.bearing_strength(db, t, Fu, lc_edge)
    i, _ = B.bearing_strength(db, t, Fu, lc_int)
    return min(cap, e) + (n - 1) * min(cap, i), e, i


def analyze(model: dict) -> dict:
    steps = Steps()
    beam = Member(model.get("beam") or "W18x50", model.get("beam_grade"))
    if beam.family not in ("W", "M", "S", "HP", "C", "MC"):
        raise DesignError("The supported beam must be an I-shape or channel.")
    Ru = num(model.get("Ru"), "Ru", 0, 2000)
    n = int(num(model.get("n"), "Bolt rows", 2, 12, default=3))
    s = num(model.get("s"), "Bolt spacing", 2, 6, default=3)
    db = num(model.get("db"), "Bolt diameter", 0.5, 1.25, default=0.75)
    grade = model.get("bolt") or "A325"
    threads = model.get("threads") or "N"
    ang = shapes.get(model.get("angle") or "L4x3-1/2x5/16")
    if ang["family"] != "L":
        raise DesignError("Choose a single angle (L) for the connection angles.")
    agr = materials.plate(model.get("angle_grade") or "A36")
    ta = ang["t"]
    long_leg, short_leg = max(ang["d"], ang["b"]), min(ang["d"], ang["b"])
    osl = model.get("osl") or "long"
    leg_s = long_leg if osl == "long" else short_leg      # outstanding (support) leg
    leg_b = short_leg if osl == "long" else long_leg      # leg on the beam web
    Lev = num(model.get("Lev"), "Angle vertical edge distance", 0.5, 6, default=1.25)
    g_b = num(model.get("g_beam"), "Gage, beam-web leg", 0.75, leg_b, default=min(2.25, leg_b - 1))
    g_s = num(model.get("g_support"), "Gage, support leg", 0.75, leg_s, default=min(2.5, leg_s - 1))
    setback = num(model.get("setback"), "Setback", 0, 1.5, default=0.5)
    t_sup = num(model.get("support_t"), "Support thickness", 0.1, 6, default=0.5)
    Fu_sup = num(model.get("support_Fu"), "Support Fu", 36, 120, default=65)
    cope_c = num(model.get("cope_top"), "Cope length", 0, 24, default=0)
    cope_dc = num(model.get("cope_depth"), "Cope depth", 0, 12, default=0)

    bs = beam.s
    tw, d = bs["tw"], bs["d"]
    dh = B.hole_dia(db, "STD")
    dn = dh + 1 / 16                     # hole width for net area (B4.3b)
    L = (n - 1) * s + 2 * Lev
    T = d - 2 * bs["kdes"]
    Leh_a = leg_b - g_b                  # beam-web leg: bolt to toe
    Leh_s = leg_s - g_s                  # support leg: bolt to toe
    Leh_b = g_b - setback                # bolt to end of beam
    gage_across = 2 * g_s + tw + 2 * 0   # support bolts, centre to centre across the beam
    checks = []
    steps.head("Geometry")
    steps.add("Angles", f"2{ang['shape']} ({agr['grade']}), OSL {frac(leg_s)} in", "")
    steps.add("Angle length L = (n−1)s + 2Lev", L, "in")
    steps.add("Gage across support bolts = 2g + tw", gage_across, "in")

    me = B.min_edge(db)
    checks += [
        limit("Angle length L ≤ T", L, T if cope_dc == 0 else T - cope_dc + bs["kdes"], kind="max",
              ref="Manual Part 10", unit="in"),
        limit("Angle length L ≥ T/2 (stability)", L, T / 2, ref="Manual Part 10", unit="in"),
        limit("Angle thickness ≤ 5/8 in (flexibility)", ta, 0.625, kind="max", ref="Manual Part 10", unit="in"),
        limit("Vertical edge distance", Lev, me, ref="Table J3.4", unit="in"),
        limit("Edge distance, beam-web leg", Leh_a, me, ref="Table J3.4", unit="in"),
        limit("Edge distance, support leg", Leh_s, me, ref="Table J3.4", unit="in"),
        limit("Beam end edge distance", Leh_b, me, ref="Table J3.4", unit="in"),
        limit("Bolt spacing ≥ 2-2/3 db", s, 2.667 * db, ref="J3.3", unit="in"),
        limit("Entering clearance, g on beam leg ≥ ~1-1/4 in", g_b, 1.25, ref="Manual Table 7-15 (approx.)", unit="in"),
    ]

    # ---- bolts through the beam web: double shear
    rv2 = B.shear_strength(db, grade, threads, planes=2)
    rv1 = B.shear_strength(db, grade, threads, planes=1)
    lc_e = Lev - dh / 2
    lc_i = s - dh
    def br(tt, Fu, lc):
        return B.bearing_strength(db, tt, Fu, lc)[0]

    # beam-web side: per bolt, min of double shear, bearing/tearout on the two angles
    # (2·ta) and on the beam web (J3.6, J3.11). The top bolt is at the angle edge, and
    # at the cope edge of a coped beam.
    if cope_dc > 0:
        Lev_b = num(model.get("Lev_beam"), "Beam vertical edge distance", 0.5, 24, default=Lev)
        web_top = br(tw, beam.Fu, Lev_b - dh / 2)
    else:
        Lev_b = Lev
        web_top = br(tw, beam.Fu, lc_i)
    web_int = br(tw, beam.Fu, lc_i)
    ang2_top, ang2_int = br(2 * ta, agr["Fu"], lc_e), br(2 * ta, agr["Fu"], lc_i)
    r_top_b = min(rv2, ang2_top, web_top)
    r_int_b = min(rv2, ang2_int, web_int)
    phiRn_b = r_top_b + (n - 1) * r_int_b
    steps.head("Bolts through the beam web (double shear)")
    steps.add("φrn shear, 2 planes", rv2, "kip/bolt", ref="Eq. J3-1")
    steps.add("φrn bearing/tearout on angles (2·ta), top / interior", f"{ang2_top:.1f} / {ang2_int:.1f}", "kip", ref="Eq. J3-6")
    steps.add("φrn bearing/tearout on beam web, top / interior", f"{web_top:.1f} / {web_int:.1f}", "kip", ref="Eq. J3-6")
    steps.add("φRn = Σ min(shear, bearing) per bolt", phiRn_b, "kip", ref="J3.6, J3.11")
    checks.append(check("Bolts at beam web (shear, bearing, tearout)", Ru, phiRn_b, ref="J3.6, J3.11", unit="kip"))

    # support side: 2n bolts in single shear; per bolt min of shear, angle (ta), support
    sup = br(t_sup, Fu_sup, lc_i)
    r_top_s = min(rv1, br(ta, agr["Fu"], lc_e), sup)
    r_int_s = min(rv1, br(ta, agr["Fu"], lc_i), sup)
    phiRn_s = 2 * (r_top_s + (n - 1) * r_int_s)
    steps.head("Bolts to the support (single shear)")
    steps.add("φrn shear, 1 plane", rv1, "kip/bolt", ref="Eq. J3-1")
    steps.add("φrn per bolt, top / interior", f"{r_top_s:.1f} / {r_int_s:.1f}", "kip")
    steps.add("φRn = 2 Σ min(shear, bearing) per bolt", phiRn_s, "kip", ref="J3.6, J3.11")
    checks.append(check("Bolts at support (shear, bearing, tearout)", Ru, phiRn_s, ref="J3.6, J3.11", unit="kip"))

    # ---- angles: shear yielding, rupture, block shear (2 angles)
    sy = 2 * 1.00 * 0.6 * agr["Fy"] * L * ta
    sr = 2 * 0.75 * 0.6 * agr["Fu"] * (L - n * dn) * ta
    Agv = (L - Lev) * ta
    Anv = (L - Lev - (n - 0.5) * dn) * ta
    bs_b = 2 * _block_shear(Agv, Anv, (Leh_a - dn / 2) * ta, agr["Fy"], agr["Fu"])
    bs_s = 2 * _block_shear(Agv, Anv, (Leh_s - dn / 2) * ta, agr["Fy"], agr["Fu"])
    steps.head("Angles")
    steps.add("Shear yielding 2·1.00·0.6Fy·L·ta", sy, "kip", ref="Eq. J4-3")
    steps.add("Shear rupture 2·0.75·0.6Fu·(L − n(dh + 1/16))·ta", sr, "kip", ref="Eq. J4-4")
    steps.add("Block shear, beam-web legs", bs_b, "kip", ref="Eq. J4-5")
    steps.add("Block shear, support legs", bs_s, "kip", ref="Eq. J4-5")
    checks += [
        check("Angle shear yielding", Ru, sy, ref="J4.2(a)", unit="kip"),
        check("Angle shear rupture", Ru, sr, ref="J4.2(b)", unit="kip"),
        check("Angle block shear, beam-web legs", Ru, bs_b, ref="J4.3", unit="kip"),
        check("Angle block shear, support legs", Ru, bs_s, ref="J4.3", unit="kip"),
    ]

    # ---- beam web
    checks += beam_web_checks(beam, Ru, n, s, dh, Lev_b, Leh_b, cope_c, cope_dc, setback, steps)

    sm = summarize(checks)
    notes = [
        "Eccentricity on the bolt groups is neglected for the usual gages (Manual Part 10).",
        "Support bolts: check the supporting member (column web or girder web) for shear and local effects separately.",
        "Bolt entering and tightening clearances should be confirmed with Manual Tables 7-15 and 7-16.",
    ]
    if 2 * g_s + tw < 5.5:
        notes.append("Gage across the support bolts is tight for a column flange; confirm workable gage.")
    return {
        "ok": sm["ok"], "max_dcr": sm["max_dcr"], "governing": sm["governing"],
        "checks": checks, "steps": steps.list(), "notes": notes,
        "geometry": {"L": L, "n": n, "s": s, "Lev": Lev, "g_b": g_b, "g_s": g_s, "leg_b": leg_b, "leg_s": leg_s,
                     "ta": ta, "setback": setback, "beam_d": d, "beam_tw": tw, "beam_tf": bs["tf"], "beam_bf": bs["bf"],
                     "kdes": bs["kdes"], "cope_c": cope_c, "cope_dc": cope_dc, "db": db, "dh": dh,
                     "db_frac": frac(db), "angle": ang["shape"], "gage_across": gage_across},
        "beam": {"name": beam.name, "grade": beam.grade},
        "capacity": min(c["capacity"] for c in checks if c.get("dcr") is not None),
    }


def design(model: dict, count=5):
    """Fewest bolt rows, then the lightest angle with the same leg sizes, that work."""
    base = shapes.get(model.get("angle") or "L4x3-1/2x5/16")
    legs = (max(base["d"], base["b"]), min(base["d"], base["b"]))
    same = sorted((s for s in shapes.all_shapes(("L",))
                   if (max(s["d"], s["b"]), min(s["d"], s["b"])) == legs and s["t"] <= 0.625 + 1e-9),
                  key=lambda s: s["t"])
    out = []
    for n in range(2, 13):
        for a in same:
            try:
                r = analyze(dict(model, n=n, angle=a["shape"]))
            except DesignError:
                continue
            if r["ok"]:
                out.append({"n": n, "angle": a["shape"], "L": r["geometry"]["L"],
                            "max_dcr": round(r["max_dcr"], 3), "governing": r["governing"]})
                break
        if len(out) >= count:
            break
    return out
