"""Bolted flange-plate (BFP) moment connection, beam to column flange, for wind and
gravity moments (not a seismic prequalified connection). AISC Manual 16th Ed. Part 12
with AISC 360-22 Chapters F13, J3, J4 and J10. Units: kip, inch, ksi.

The flange force Puf = Mu / (d + tp) is carried by a top and a bottom plate, each
welded to the column flange and bolted to the beam flange (bolts in single shear).
The beam web is connected separately for shear (for example with a shear tab).

model = {
  "beam": "W18x50", "column": "W14x90", "Mu": 200,          # kip-ft
  "plate_t": 0.75, "plate_b": 8, "plate_grade": "A572 Gr. 50",
  "db": 0.875, "bolt": "A325", "threads": "N", "rows": 4, "s": 3, "g": 4,
  "Le": 1.5,           # end edge distance: last bolt row to plate end and first row to beam end
  "gap": 2.0,          # column face to first bolt row (unbraced length of the compression plate)
  "weld": "CJP" | "fillet", "w": 0.5, "FEXX": 70,
  "two_sided": false, "Pu_col": 0, "Vu_col": 0              # column axial load and story shear (kip)
}
"""
from __future__ import annotations

import math

from .. import materials
from ..common import E, DesignError, num, check, limit, summarize, Steps, frac
from ..members import Member
from . import bolts as B
from .shear_tab import _block_shear


def analyze(model: dict) -> dict:
    steps = Steps()
    beam = Member(model.get("beam") or "W18x50", model.get("beam_grade"))
    col = Member(model.get("column") or "W14x90", model.get("column_grade"))
    for m, what in ((beam, "beam"), (col, "column")):
        if m.family not in ("W", "M", "HP", "S"):
            raise DesignError(f"The {what} must be a W, M, S or HP shape.")
    Mu = num(model.get("Mu"), "Mu", 0, 1e5) * 12                      # kip-in
    tp = num(model.get("plate_t"), "Flange plate thickness", 0.25, 3, default=0.75)
    bp = num(model.get("plate_b"), "Flange plate width", 3, 30, default=8)
    pl = materials.plate(model.get("plate_grade") or "A572 Gr. 50")
    db = num(model.get("db"), "Bolt diameter", 0.5, 1.5, default=0.875)
    grade = model.get("bolt") or "A325"
    threads = model.get("threads") or "N"
    nr = int(num(model.get("rows"), "Bolt rows", 1, 12, default=4))
    s = num(model.get("s"), "Row spacing", 1.5, 8, default=3)
    g = num(model.get("g"), "Gage across the flange", 2, 14, default=4)
    Le = num(model.get("Le"), "End edge distance", 0.75, 6, default=1.5)
    gap = num(model.get("gap"), "Column face to first bolt row", 0.5, 12, default=2.0)
    weld = model.get("weld") or "CJP"
    w = num(model.get("w"), "Fillet weld size", 0.125, 1.25, default=0.5)
    FEXX = num(model.get("FEXX"), "FEXX", 60, 120, default=70)
    two_sided = bool(model.get("two_sided"))
    Pu_col = num(model.get("Pu_col"), "Column axial load", 0, 1e5, default=0)
    Vu_col = num(model.get("Vu_col"), "Column story shear", 0, 1e5, default=0)

    b, c = beam.s, col.s
    d, bf, tf = b["d"], b["bf"], b["tf"]
    dh = B.hole_dia(db, "STD")
    dn = dh + 1 / 16
    nb = 2 * nr
    checks = []
    steps.head("Flange force")
    Puf = Mu / (d + tp)
    steps.add("Puf = Mu / (d + tp)", Puf, "kip", ref="Manual Part 12")

    # ---- geometry
    me = B.min_edge(db)
    checks += [
        limit("Bolt spacing ≥ 2-2/3 db", s, 2.667 * db, ref="J3.3", unit="in"),
        limit("End edge distance", Le, me, ref="Table J3.4", unit="in"),
        limit("Edge distance, plate (bp − g)/2", (bp - g) / 2, me, ref="Table J3.4", unit="in"),
        limit("Edge distance, beam flange (bf − g)/2", (bf - g) / 2, me, ref="Table J3.4", unit="in"),
        limit("Workable gage g ≥ beam tw + 2·(bolt clearance)", g, b["tw"] + 2 * (db + 0.5), ref="Manual Table 7-15 (approx.)", unit="in"),
    ]

    # ---- beam flange rupture, F13.1
    Afg = bf * tf
    Afn = Afg - 2 * dn * tf
    Yt = 1.0 if beam.Fy / beam.Fu <= 0.8 else 1.1
    flex = beam.flexure("x", 0.0)
    Mn_beam = flex["Mn"]
    steps.head("Beam flange with holes (F13.1)")
    steps.add("Afg, Afn", f"{Afg:.2f}, {Afn:.2f}", "in²")
    if beam.Fu * Afn < Yt * beam.Fy * Afg:
        Mn_beam = min(Mn_beam, beam.Fu * Afn / Afg * b["Sx"])
        steps.add("Fu·Afn < Yt·Fy·Afg: Mn = Fu·Afn/Afg·Sx", Mn_beam / 12, "kip-ft", ref="Eq. F13-1")
    else:
        steps.add("Fu·Afn ≥ Yt·Fy·Afg: no reduction", Mn_beam / 12, "kip-ft")
    checks.append(check("Beam flexure with flange holes", Mu / 12, 0.9 * Mn_beam / 12, ref="F13.1", unit="kip-ft"))

    # ---- bolts: single shear, bearing/tearout on plate and beam flange
    rv = B.shear_strength(db, grade, threads)
    lc_i, lc_e = s - dh, Le - dh / 2

    def line_sum(t, Fu):
        e = B.bearing_strength(db, t, Fu, lc_e)[0]
        i = B.bearing_strength(db, t, Fu, lc_i)[0]
        return 2 * (min(rv, e) + (nr - 1) * min(rv, i))     # two bolt lines

    R_bolts = min(nb * rv, line_sum(tp, pl["Fu"]), line_sum(tf, beam.Fu))
    steps.head("Bolts (single shear)")
    steps.add("φrn shear", rv, "kip/bolt", ref="Eq. J3-1")
    steps.add("Bolts per flange", nb, "")
    steps.add("φRn = Σ min(shear, bearing/tearout)", R_bolts, "kip", ref="J3.7, J3.11")
    checks.append(check("Bolts: shear and bearing/tearout", Puf, R_bolts, ref="J3.7, J3.11", unit="kip"))

    # ---- flange plate in tension
    Ag = bp * tp
    An = min(Ag - 2 * dn * tp, 0.85 * Ag)                       # J4.1(b) splice-type plate
    ty = 0.90 * pl["Fy"] * Ag
    tr = 0.75 * pl["Fu"] * An
    Lv = Le + (nr - 1) * s
    bs_out = _block_shear(2 * Lv * tp, 2 * (Lv - (nr - 0.5) * dn) * tp, 2 * ((bp - g) / 2 - dn / 2) * tp, pl["Fy"], pl["Fu"])
    bs_in = _block_shear(2 * Lv * tp, 2 * (Lv - (nr - 0.5) * dn) * tp, (g - dn) * tp, pl["Fy"], pl["Fu"])
    steps.head("Flange plate")
    steps.add("Tension yielding φ0.9·Fy·Ag", ty, "kip", ref="Eq. J4-1")
    steps.add("An = min(Ag − 2(dh + 1/16)tp, 0.85Ag)", An, "in²", ref="J4.1(b)")
    steps.add("Tension rupture φ0.75·Fu·An", tr, "kip", ref="Eq. J4-2")
    checks += [
        check("Plate tension yielding", Puf, ty, ref="J4.1(a)", unit="kip"),
        check("Plate tension rupture", Puf, tr, ref="J4.1(b)", unit="kip"),
        check("Plate block shear", Puf, min(bs_out, bs_in), ref="J4.3", unit="kip"),
    ]
    # beam flange block shear (tension planes to the flange edges)
    Lvb = Le + (nr - 1) * s
    bs_f = _block_shear(2 * Lvb * tf, 2 * (Lvb - (nr - 0.5) * dn) * tf, 2 * ((bf - g) / 2 - dn / 2) * tf, beam.Fy, beam.Fu)
    checks.append(check("Beam flange block shear", Puf, bs_f, ref="J4.3", unit="kip"))

    # ---- flange plate in compression, J4.4
    r = tp / math.sqrt(12)
    KLr = 0.65 * gap / r
    if KLr <= 25:
        Pn = pl["Fy"] * Ag
        eq = "J4-6"
    else:
        Fe = math.pi ** 2 * E / KLr ** 2
        Fcr = 0.658 ** (pl["Fy"] / Fe) * pl["Fy"] if pl["Fy"] / Fe <= 2.25 else 0.877 * Fe
        Pn = Fcr * Ag
        eq = "Chapter E"
    steps.add("KL/r = 0.65·gap/(tp/√12)", KLr, "", ref="J4.4")
    checks.append(check("Plate compression", Puf, 0.9 * Pn, ref=f"J4.4 ({eq})", unit="kip"))

    # ---- weld to the column flange
    if weld == "fillet":
        Rw = 2 * 1.5 * 0.75 * 0.6 * FEXX * 0.707 * w * bp       # transverse load: 1.5 directional factor
        steps.add("Fillet welds, both sides: 2·1.5·φ0.6FEXX·0.707w·bp", Rw, "kip", ref="Eq. J2-4, J2-5")
        checks.append(check("Plate-to-column fillet welds", Puf, Rw, ref="J2.4", unit="kip"))
    else:
        steps.add("CJP groove weld", "matching filler: develops the plate", "", ref="Table J2.5")

    # ---- column, J10 (flange forces)
    cs = col.s
    tfc, twc, kc, dc = cs["tf"], cs["tw"], cs.get("kdes") or cs["k"], cs["d"]
    lb = tp + (2 * w if weld == "fillet" else 0)
    flb = 0.90 * 6.25 * col.Fy * tfc ** 2
    wly = 1.00 * col.Fy * twc * (5 * kc + lb)
    wcr = 0.75 * 0.80 * twc ** 2 * (1 + 3 * (lb / dc) * (twc / tfc) ** 1.5) * math.sqrt(E * col.Fy * tfc / twc)
    steps.head("Column (J10)")
    steps.add("Flange local bending φ0.9·6.25·Fyf·tf²", flb, "kip", ref="Eq. J10-1")
    steps.add("Web local yielding 1.0·Fyw·tw(5k + lb)", wly, "kip", ref="Eq. J10-2")
    steps.add("Web local crippling", wcr, "kip", ref="Eq. J10-4")
    checks += [
        check("Column flange local bending (tension flange)", Puf, flb, ref="J10.1", unit="kip"),
        check("Column web local yielding", Puf, wly, ref="J10.2", unit="kip"),
        check("Column web local crippling (compression flange)", Puf, wcr, ref="J10.3", unit="kip"),
    ]
    if two_sided:
        h_c = dc - 2 * kc
        wcb = 0.90 * 24 * twc ** 3 * math.sqrt(E * col.Fy) / h_c
        steps.add("Web compression buckling φ0.9·24tw³√(EFy)/h", wcb, "kip", ref="Eq. J10-8")
        checks.append(check("Column web compression buckling", Puf, wcb, ref="J10.5", unit="kip"))
    # panel zone shear, J10.6 (deformation of the panel not considered in frame stability)
    Py = col.Fy * col.A
    Vpz = (2 if two_sided else 1) * Puf - Vu_col
    if Pu_col <= 0.4 * Py:
        Rv = 0.90 * 0.60 * col.Fy * dc * twc
        eqv = "J10-9"
    else:
        Rv = 0.90 * 0.60 * col.Fy * dc * twc * (1.4 - Pu_col / Py)
        eqv = "J10-10"
    steps.add("Panel zone shear Σ Puf − Vcol", Vpz, "kip")
    steps.add("φRv", Rv, "kip", ref=f"Eq. {eqv}")
    checks.append(check("Column panel zone shear", Vpz, Rv, ref=f"J10.6 ({eqv})", unit="kip"))

    sm = summarize(checks)
    col_ng = [c["name"] for c in checks if c["name"].startswith("Column") and not c["ok"]]
    notes = [
        "Flange force Puf = Mu/(d + tp); the beam web carries the shear through a separate connection.",
        "Not a prequalified seismic connection (AISC 358); for wind and gravity moment frames.",
        "Column checks assume the flange force is applied away from the column end (more than d from it).",
    ]
    if col_ng:
        notes.append("Column needs reinforcement: " + ", ".join(n.lower() for n in col_ng)
                     + ". Add continuity plates (J10.7) and/or a web doubler (J10.9), or choose a heavier column.")
    return {
        "ok": sm["ok"], "max_dcr": sm["max_dcr"], "governing": sm["governing"],
        "checks": checks, "steps": steps.list(), "notes": notes, "Puf": Puf,
        "geometry": {"d": d, "bf": bf, "tf": tf, "tw": b["tw"], "tp": tp, "bp": bp, "nr": nr, "s": s, "g": g,
                     "Le": Le, "gap": gap, "db": db, "dh": dh, "dc": dc, "bfc": cs["bf"], "tfc": tfc, "twc": twc,
                     "plate_len": gap + (nr - 1) * s + Le, "tp_frac": frac(tp), "db_frac": frac(db),
                     "weld": weld, "w_frac": frac(w)},
        "beam": {"name": beam.name, "grade": beam.grade}, "column": {"name": col.name, "grade": col.grade},
        "col_reinforcement": bool(col_ng),
    }
