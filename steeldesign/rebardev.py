"""Development and splice lengths of deformed bars per ACI 318-19 Chapter 25.

For one set of project conditions (f'c, grade, lightweight or normalweight concrete,
coating, cover and spacing) the module tabulates, for #3 to #18 bars:

* tension development length by the simplified table (25.4.2.3) and by the detailed
  equation (25.4.2.4), each for top bars and other bars;
* Class A and Class B tension lap splices (25.5.2);
* compression development (25.4.9) and compression lap splices (25.5.5);
* standard hooks in tension (25.4.3) and headed bars in tension (25.4.4).

Lengths are in inches; f'c in psi; fy in ksi (40, 60, 80 or 100).
"""
from __future__ import annotations

import math

from .common import DesignError, num, limit, Steps
from .concretebeam import BARS

SIZES = ["#3", "#4", "#5", "#6", "#7", "#8", "#9", "#10", "#11", "#14", "#18"]


def psi_g(fy):
    """Reinforcement grade factor, Table 25.4.2.5."""
    return 1.0 if fy <= 60 else 1.15 if fy <= 80 else 1.3


def psi_e_tension(coating, cover, clear, db):
    """Epoxy factor, Table 25.4.2.5: 1.5 with cover < 3db or clear spacing < 6db, else 1.2."""
    if coating != "epoxy":
        return 1.0
    return 1.5 if (cover < 3 * db or clear < 6 * db) else 1.2


def _cap_te(pt, pe):
    return min(pt * pe, 1.7)


def ld_simplified(db, fc, fy, lam=1.0, psi_t=1.0, psi_e=1.0, good=True, minimum=True):
    """Tension development length by Table 25.4.2.3. fy ksi, f'c psi, result in inches.

    good: clear spacing ≥ db and cover ≥ db with at least minimum ties or stirrups, or
    clear spacing ≥ 2db and cover ≥ db. Otherwise the 'other cases' row applies.
    """
    sq = min(math.sqrt(fc), 100.0)
    small = db <= 0.75 + 1e-9
    if good:
        den = 25.0 if small else 20.0
        k = 1.0
    else:
        den = 50.0 if small else 40.0
        k = 3.0
    ld = k * fy * 1000 * _cap_te(psi_t, psi_e) * psi_g(fy) / (den * lam * sq) * db
    return max(ld, 12.0) if minimum else ld


def ld_detailed(db, fc, fy, cb, Ktr=0.0, lam=1.0, psi_t=1.0, psi_e=1.0, minimum=True):
    """Tension development length by Eq. (25.4.2.4a) with (cb + Ktr)/db ≤ 2.5."""
    sq = min(math.sqrt(fc), 100.0)
    conf = min(2.5, (cb + Ktr) / db)
    ps = 0.8 if db <= 0.75 + 1e-9 else 1.0
    ld = 3.0 / 40.0 * fy * 1000 / (lam * sq) * _cap_te(psi_t, psi_e) * ps * psi_g(fy) / conf * db
    return max(ld, 12.0) if minimum else ld


def ldc(db, fc, fy, lam=1.0, psi_r=1.0):
    """Compression development length, 25.4.9.2, not less than 8 in."""
    sq = min(math.sqrt(fc), 100.0)
    return max(fy * 1000 * psi_r / (50 * lam * sq) * db, 0.0003 * fy * 1000 * psi_r * db, 8.0)


def lap_compression(db, fc, fy, tension_lap=None):
    """Compression lap splice, 25.5.5.1, not less than 12 in; one third longer for f'c < 3000 psi."""
    f = fy * 1000
    if fy <= 60:
        l = 0.0005 * f * db
    else:
        l = (0.0009 * f - 24) * db
        if fy > 80 and tension_lap is not None:
            l = max(l, tension_lap)
    l = max(l, 12.0)
    return l * 4 / 3 if fc < 3000 else l


def psi_c(fc):
    """Concrete strength factor for hooks and heads, Tables 25.4.3.2 and 25.4.4.3."""
    return fc / 15000 + 0.6 if fc < 6000 else 1.0


def ldh(db, fc, fy, lam=1.0, psi_e=1.0, psi_r=1.6, psi_o=1.25):
    """Standard hook in tension, 318-19 Eq. (25.4.3.1a): fy ψe ψr ψo ψc / (55 λ √f'c) × db^1.5."""
    sq = min(math.sqrt(fc), 100.0)
    return max(fy * 1000 * psi_e * psi_r * psi_o * psi_c(fc) / (55 * lam * sq) * db ** 1.5, 8 * db, 6.0)


def ldt(db, fc, fy, psi_e=1.0, psi_p=1.6, psi_o=1.25):
    """Headed bar in tension, 318-19 Eq. (25.4.4.2a): fy ψe ψp ψo ψc / (75 √f'c) × db^1.5."""
    sq = min(math.sqrt(fc), 100.0)
    return max(fy * 1000 * psi_e * psi_p * psi_o * psi_c(fc) / (75 * sq) * db ** 1.5, 8 * db, 6.0)


def analyze(model: dict) -> dict:
    fc = num(model.get("fc"), "f'c", 2500, 16000, default=4000)
    fy = num(model.get("fy"), "fy", 40, 100, default=60)
    if fy not in (40.0, 60.0, 80.0, 100.0):
        raise DesignError("fy must be 40, 60, 80 or 100 ksi.")
    light = bool(model.get("lightweight", False))
    lam = 0.75 if light else 1.0
    coating = "epoxy" if model.get("coating", "none") in ("epoxy", "dual") else "none"
    cover = num(model.get("cover"), "Clear cover to the bar", 0.5, 12, default=1.5)
    spacing = num(model.get("spacing"), "Centre-to-centre bar spacing", 1, 60, default=6)
    ties = bool(model.get("min_ties", True))
    cond = model.get("condition", "auto")
    if cond not in ("auto", "good", "other"):
        raise DesignError("Cover and spacing condition must be auto, good or other.")
    Atr = num(model.get("Atr"), "Atr", 0, 20, default=0)
    s_tr = num(model.get("s_tr"), "Spacing of transverse reinforcement", 0, 60, default=0)
    n_tr = num(model.get("n_tr"), "Bars developed along the splitting plane", 1, 60, default=1)
    Ktr = 40 * Atr / (s_tr * n_tr) if (Atr > 0 and s_tr > 0) else 0.0
    cb_in = model.get("cb")
    cb_user = None if cb_in in (None, "") else num(cb_in, "cb", 0.25, 12)
    basis = model.get("splice_basis", "detailed")
    if basis not in ("detailed", "simplified"):
        raise DesignError("Splice basis must be detailed or simplified.")
    confined_c = bool(model.get("comp_confined", False))
    hook_conf = bool(model.get("hook_confined", False))
    hook_cover = bool(model.get("hook_side_cover", False))
    head_ties = bool(model.get("head_ties", False))
    sq = min(math.sqrt(fc), 100.0)
    pg, pc = psi_g(fy), psi_c(fc)
    pe_h = 1.2 if coating == "epoxy" else 1.0
    pr_c = 0.75 if confined_c else 1.0

    rows, detail = [], {}
    for size in SIZES:
        db, Ab = BARS[size]
        clear = spacing - db
        if clear <= 0:
            raise DesignError(f"Bar spacing of {spacing:g} in leaves no clear distance between {size} bars.")
        pe = psi_e_tension(coating, cover, clear, db)
        good = cond == "good" or (cond == "auto" and cover >= db - 1e-9 and (clear >= 2 * db - 1e-9 or (ties and clear >= db - 1e-9)))
        cb = cb_user if cb_user is not None else min(cover + db / 2, spacing / 2)
        conf = min(2.5, (cb + Ktr) / db)
        big = size in ("#14", "#18")
        r = {"size": size, "db": db, "Ab": Ab, "psi_e": pe, "psi_s": 0.8 if db <= 0.75 else 1.0, "good": good, "cb": cb, "conf": conf, "clear": clear}
        raw = {}
        for tag, pt in (("top", 1.3), ("other", 1.0)):
            r[f"ld_simple_{tag}"] = ld_simplified(db, fc, fy, lam, pt, pe, good)
            r[f"ld_detail_{tag}"] = ld_detailed(db, fc, fy, cb, Ktr, lam, pt, pe)
            raw[tag] = (ld_detailed(db, fc, fy, cb, Ktr, lam, pt, pe, minimum=False) if basis == "detailed"
                        else ld_simplified(db, fc, fy, lam, pt, pe, good, minimum=False))
            # 25.5.1.4 / 25.5.2.1: ld for splices is taken without the 12 in minimum; laps of #14 and #18 are not permitted
            r[f"lap_a_{tag}"] = None if big else max(1.0 * raw[tag], 12.0)
            r[f"lap_b_{tag}"] = None if big else max(1.3 * raw[tag], 12.0)
        r["ldc"] = ldc(db, fc, fy, lam, pr_c)
        r["lap_c"] = None if big else lap_compression(db, fc, fy, r["lap_b_other"])
        pr = 1.0 if (hook_conf and not big) else 1.6
        po = 1.0 if (hook_cover and not big) else 1.25
        r["psi_r"], r["psi_o"] = pr, po
        r["ldh"] = ldh(db, fc, fy, lam, pe_h, pr, po)
        pp = 1.0 if head_ties else 1.6
        head_ok = not big and fy <= 60 and not light
        r["ldt"] = ldt(db, fc, fy, pe_h, pp, po) if head_ok else None
        rows.append(r)
        detail[size] = (raw, pp)

    sel = str(model.get("detail_bar", "#5")).strip()
    sel = sel if sel.startswith("#") else "#" + sel
    if sel not in BARS or sel not in SIZES:
        raise DesignError(f"Unknown bar size '{sel}'.")
    r = next(x for x in rows if x["size"] == sel)
    raw, pp = detail[sel]
    db = r["db"]
    big = sel in ("#14", "#18")
    stp = Steps()
    stp.head(f"{sel} bar: factors")
    stp.add("db", db, "in")
    stp.add("√f'c", sq, "psi", "not more than 100 psi", "ACI 25.4.1.4")
    stp.add("λ", lam, "", "lightweight concrete" if light else "normalweight concrete", "ACI Table 25.4.2.5")
    stp.add("ψg", pg, "", f"Grade {fy:g}", "ACI Table 25.4.2.5")
    stp.add("ψe", r["psi_e"], "", ("epoxy: 1.5 where cover < 3db or clear spacing < 6db, otherwise 1.2" if coating == "epoxy" else "uncoated or galvanized"), "ACI Table 25.4.2.5")
    stp.add("ψs", r["psi_s"], "", "0.8 for #6 and smaller, 1.0 for #7 and larger (detailed equation only)", "ACI Table 25.4.2.5")
    stp.add("ψt", 1.3, "", "top bars: more than 12 in of fresh concrete below; 1.0 for other bars", "ACI Table 25.4.2.5")
    stp.add("ψt ψe, top bars", _cap_te(1.3, r["psi_e"]), "", "product not more than 1.7", "ACI Table 25.4.2.5")
    stp.head("Tension development, simplified")
    small = db <= 0.75
    den = (25 if small else 20) if r["good"] else (50 if small else 40)
    stp.add("Case", "spacing and cover condition met" if r["good"] else "other cases", "",
            f"clear spacing {r['clear']:.2f} in = {r['clear'] / db:.2f} db, cover {cover:g} in = {cover / db:.2f} db", "ACI Table 25.4.2.3")
    stp.add("ld, other bars", r["ld_simple_other"], "in", f"{'3 ' if not r['good'] else ''}fy ψt ψe ψg / ({den} λ √f'c) × db ≥ 12 in", "ACI Table 25.4.2.3")
    stp.add("ld, top bars", r["ld_simple_top"], "in", "ψt = 1.3")
    stp.head("Tension development, detailed")
    stp.add("cb", r["cb"], "in", "entered" if cb_user is not None else f"min(cover + db/2 = {cover + db / 2:.3f}, half the bar spacing = {spacing / 2:.3f})", "ACI 25.4.2.4")
    stp.add("Ktr", Ktr, "in", f"40 Atr / (s n) = 40 × {Atr:g} / ({s_tr:g} × {n_tr:g})" if Ktr > 0 else "taken as zero", "ACI Eq. (25.4.2.4b)")
    stp.add("(cb + Ktr) / db", r["conf"], "", f"({r['cb']:.3f} + {Ktr:.3f}) / {db:g}, not more than 2.5", "ACI 25.4.2.4")
    stp.add("ld, other bars", r["ld_detail_other"], "in", "(3/40) (fy / λ√f'c) ψt ψe ψs ψg / ((cb + Ktr)/db) × db ≥ 12 in", "ACI Eq. (25.4.2.4a)")
    stp.add("ld, top bars", r["ld_detail_top"], "in", "ψt = 1.3")
    stp.head("Tension lap splices")
    if big:
        stp.add("Lap splices", "not permitted", "", "bars larger than #11", "ACI 25.5.1.1")
    else:
        stp.add("ld used for splices, other bars", raw["other"], "in", f"{basis} method, without the 12 in minimum", "ACI 25.5.1.4")
        stp.add("Class A, other bars", r["lap_a_other"], "in", "1.0 ld ≥ 12 in", "ACI Table 25.5.2.1")
        stp.add("Class B, other bars", r["lap_b_other"], "in", "1.3 ld ≥ 12 in", "ACI Table 25.5.2.1")
        stp.add("Class A, top bars", r["lap_a_top"], "in", "1.0 ld ≥ 12 in")
        stp.add("Class B, top bars", r["lap_b_top"], "in", "1.3 ld ≥ 12 in")
    stp.head("Compression")
    stp.add("ψr", pr_c, "", "0.75 inside a spiral, closely spaced ties or hoops; otherwise 1.0", "ACI Table 25.4.9.3")
    stp.add("ldc", r["ldc"], "in", f"max(fy ψr / (50 λ √f'c) × db = {fy * 1000 * pr_c / (50 * lam * sq) * db:.2f}, 0.0003 fy ψr db = {0.0003 * fy * 1000 * pr_c * db:.2f}, 8 in)", "ACI 25.4.9.1, 25.4.9.2")
    if big:
        stp.add("Compression lap", "not permitted", "", "bars larger than #11, except to smaller bars per 25.5.5.3", "ACI 25.5.5.1")
    else:
        expr = "0.0005 fy db" if fy <= 60 else "(0.0009 fy − 24) db" + (", not less than the tension lap" if fy > 80 else "")
        stp.add("Compression lap", r["lap_c"], "in", expr + " ≥ 12 in" + (", × 4/3 for f'c < 3000 psi" if fc < 3000 else ""), "ACI 25.5.5.1")
    stp.head("Standard hook in tension")
    stp.add("ψe", pe_h, "", "1.2 for epoxy-coated bars", "ACI Table 25.4.3.2")
    stp.add("ψr", r["psi_r"], "", "1.0 with confining ties (Ath ≥ 0.4 Ahs) or hooked bars spaced ≥ 6db, #11 and smaller; otherwise 1.6", "ACI Table 25.4.3.2")
    stp.add("ψo", r["psi_o"], "", "1.0 inside a column core with side cover ≥ 2.5 in, or with side cover ≥ 6db, #11 and smaller; otherwise 1.25", "ACI Table 25.4.3.2")
    stp.add("ψc", pc, "", "f'c / 15,000 + 0.6 below 6000 psi, otherwise 1.0", "ACI Table 25.4.3.2")
    stp.add("ldh", r["ldh"], "in", f"max(fy ψe ψr ψo ψc / (55 λ √f'c) × db^1.5 = {fy * 1000 * pe_h * r['psi_r'] * r['psi_o'] * pc / (55 * lam * sq) * db ** 1.5:.2f}, 8db = {8 * db:.2f}, 6 in)", "ACI 25.4.3.1")
    stp.head("Headed bar in tension")
    if r["ldt"] is None:
        stp.add("ldt", "not applicable", "", "limited to #11 and smaller, fy ≤ 60 ksi, normalweight concrete", "ACI 25.4.4.1")
    else:
        stp.add("ψp", pp, "", "1.0 with parallel ties (Att ≥ 0.3 Ahs) or bars spaced ≥ 6db; otherwise 1.6", "ACI Table 25.4.4.3")
        stp.add("ldt", r["ldt"], "in", f"max(fy ψe ψp ψo ψc / (75 √f'c) × db^1.5 = {fy * 1000 * pe_h * pp * r['psi_o'] * pc / (75 * sq) * db ** 1.5:.2f}, 8db = {8 * db:.2f}, 6 in)", "ACI 25.4.4.2")

    lims = [limit(f"{sel}: clear cover", cover, db, "ACI Table 25.4.2.3", "in", "min", "cover ≥ db for the shorter simplified length"),
            limit(f"{sel}: clear spacing", r["clear"], db, "ACI 25.2.1", "in", "min", "clear spacing ≥ db (and 1 in)")]
    notes = ["Development and splice lengths per ACI 318-19 Chapter 25 for deformed bars. Values are exact; round up when detailing.",
             "Top bars are horizontal bars with more than 12 in of fresh concrete cast below them (ψt = 1.3). The product ψt ψe is limited to 1.7 and √f'c to 100 psi.",
             ("The simplified-table case is chosen per bar size from the cover and spacing entered: the shorter length needs cover ≥ db and clear spacing ≥ 2db, or clear spacing ≥ db with at least minimum ties or stirrups."
              if cond == "auto" else f"The simplified table uses the '{'cover and spacing condition met' if cond == 'good' else 'other cases'}' row for every size, as selected."),
             f"Lap splices are based on the {basis} tension development length without the 12 in minimum. Class B applies unless the steel provided is at least twice that required and no more than half the bars are spliced at one location (Table 25.5.2.1).",
             "Tension lap splices of #14 and #18 bars are not permitted (25.5.1.1). Headed-bar lengths apply only to #11 and smaller, fy up to 60 ksi and normalweight concrete, with head bearing area of at least 4 Ab, clear cover of at least 2db and centre spacing of at least 3db (25.4.4.1).",
             "Not included: the reduction for excess reinforcement (25.4.10), bundled bars (25.6), welded wire, mechanical splices, seismic development lengths of Chapter 18 (18.8.5), and the detailing of the hook itself (bend diameter and extension, Table 25.3.1)."]
    if fy >= 80:
        notes.append("For bars with fy of 80 ksi or more spaced closer than 6 in on centre, transverse reinforcement giving Ktr of at least 0.5 db is required along the development length (25.4.2.2).")
    return {"ok": True, "rows": rows, "selected": sel, "checks": [], "limits": lims, "steps": stp.list(), "notes": notes,
            "factors": {"lambda": lam, "psi_g": pg, "psi_c": pc, "sqrt_fc": sq, "Ktr": Ktr, "psi_e_hook": pe_h, "psi_r_comp": pr_c},
            "inputs": {"fc": fc, "fy": fy, "cover": cover, "spacing": spacing, "coating": coating, "lightweight": light, "basis": basis}}
