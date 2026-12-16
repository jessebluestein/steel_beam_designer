"""Beam bearing plate on concrete or masonry (AISC Manual Part 14) with web local
yielding and crippling (AISC 360-22 J10). Units: kip, inch, ksi.

model = {"beam": "W18x50", "Ru": 60, "N": 6, "B": 10, "tp": 0.75, "plate_grade": "A36",
         "fc": 3.0, "A2_ratio": 1.0, "support": "concrete" | "masonry",
         "at_end": true}
"""
from __future__ import annotations

import math

from .. import materials
from ..beam import web_local_checks
from ..common import DesignError, num, check, limit, summarize, Steps, frac
from ..members import Member


def analyze(model: dict) -> dict:
    steps = Steps()
    beam = Member(model.get("beam") or "W18x50", model.get("beam_grade"))
    if beam.family not in ("W", "M", "S", "HP", "C", "MC"):
        raise DesignError("Bearing plates are checked for I-shapes and channels.")
    s = beam.s
    Ru = num(model.get("Ru"), "Ru", 0, 5000)
    N = num(model.get("N"), "Bearing length N (along beam)", 1, 48, default=6)
    B = num(model.get("B"), "Plate width B (across beam)", s["bf"], 60, default=max(10, math.ceil(s["bf"])))
    tp = num(model.get("tp"), "Plate thickness", 0.25, 4, default=0.75)
    pl = materials.plate(model.get("plate_grade") or "A36")
    fc = num(model.get("fc"), "f'c / f'm", 1, 12, default=3.0)
    ratio = min(num(model.get("A2_ratio"), "√(A2/A1)", 1, 2, default=1.0), 2.0)
    at_end = bool(model.get("at_end", True))
    phi_c = 0.65 if (model.get("support") or "concrete") == "concrete" else 0.60
    checks = []
    for c in web_local_checks(beam, Ru, N, at_end, "at bearing", 0.0):
        checks.append(check(c["name"].replace(", at bearing", ""), Ru, c["phiRn"], ref=f"{c['ref']} Eq. {c['eq']}", unit="kip"))
    A1 = B * N
    phiPp = phi_c * (0.85 if phi_c == 0.65 else 0.80) * fc * A1 * ratio   # TMS 402: 0.80 f'm
    steps.head("Bearing on support")
    steps.add("A1 = B·N", A1, "in²")
    steps.add("φc Pp = φc·0.85f'c·A1·√(A2/A1)" if phi_c == 0.65 else "φ Pp = 0.60·0.80f'm·A1·√(A2/A1)", phiPp, "kip",
              ref="AISC 360-22 J8" if phi_c == 0.65 else "TMS 402 (bearing, φ = 0.60)")
    checks.append(check("Bearing on " + (model.get("support") or "concrete"), Ru, phiPp, ref="AISC 360-22 J8", unit="kip"))
    k = s.get("kdes") or s.get("k")
    l = B / 2 - k
    treq = math.sqrt(2.22 * Ru * l ** 2 / (A1 * pl["Fy"])) if l > 0 else 0.0     # Manual Eq. 14-1 (LRFD)
    steps.head("Plate thickness")
    steps.add("ℓ = B/2 − kdes", l, "in")
    steps.add("t_min = √(2.22·Ru·ℓ²/(A1·Fy))", treq, "in", ref="Manual Part 14")
    checks.append(limit("Bearing plate thickness", tp, treq, ref="AISC Manual Part 14", unit="in"))
    checks.append(limit("Plate width B ≥ bf", B, s["bf"], ref="Practice", unit="in"))
    sm = summarize(checks)
    return {"ok": sm["ok"], "max_dcr": sm["max_dcr"], "governing": sm["governing"],
            "checks": checks, "steps": steps.list(), "t_required": treq,
            "geometry": {"B": B, "N": N, "tp": tp, "d": s["d"], "bf": s["bf"], "tw": s["tw"], "tf": s["tf"],
                         "k": k, "tp_frac": frac(tp)},
            "beam": {"name": beam.name, "grade": beam.grade},
            "notes": ["Web checks assume the reaction is at the member end when 'at end' is set (J10.2/J10.3)."]}
