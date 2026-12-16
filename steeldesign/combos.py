"""ASCE/SEI 7-22 load combinations (the edition adopted by the 2025 CBC / 2024 IBC).

Strength combinations: Sections 2.3.1 and 2.3.6.
Service (deflection) combinations: Sections 2.4.1 and 2.4.5 (allowable stress level).

Snow is a strength-level load in ASCE 7-22, so it carries 1.0 / 0.3 / 0.15 in the
strength combinations and 0.7 / 0.1 in the allowable stress combinations.

Each combination is returned as {"name", "ref", "factors": {type: factor}}.
"E" is the horizontal seismic effect QE entered by the user; it is multiplied by
rho or by the overstrength factor, and the vertical effect Ev = 0.2*SDS*D is
folded into the dead load factor.
"""

from __future__ import annotations

LOAD_TYPES = ["D", "L", "Lr", "S", "R", "W", "E"]


def _fmt(f: float) -> str:
    s = f"{f:.3f}".rstrip("0").rstrip(".")
    return s


def _name(factors: dict) -> str:
    parts = []
    for t in LOAD_TYPES:
        f = factors.get(t, 0.0)
        if abs(f) < 1e-12:
            continue
        sign = "-" if f < 0 else "+"
        mag = abs(f)
        term = t if abs(mag - 1.0) < 1e-9 else f"{_fmt(mag)}{t}"
        parts.append((sign, term))
    if not parts:
        return "0"
    out = ("-" if parts[0][0] == "-" else "") + parts[0][1]
    for sign, term in parts[1:]:
        out += f" {sign} {term}"
    return out


def _dedupe(raw: list, present: set) -> list:
    seen, out = set(), []
    for ref, fac in raw:
        f = {t: v for t, v in fac.items() if t in present and abs(v) > 1e-12}
        if not f:
            continue
        key = tuple(round(f.get(t, 0.0), 6) for t in LOAD_TYPES)
        if key in seen:
            continue
        seen.add(key)
        out.append({"name": _name(f), "ref": ref, "factors": f})
    return out


def _eh(settings: dict) -> float:
    if settings.get("seismic_factor", "rho") == "omega":
        return float(settings.get("omega0", 2.5))
    return float(settings.get("rho", 1.3))


def strength_combos(present: set, settings: dict) -> list:
    """LRFD combinations, ASCE 7-22 Sections 2.3.1 and 2.3.6."""
    f1 = float(settings.get("L_companion", 1.0))  # 2.3.1 Exception 1 allows 0.5
    sds = float(settings.get("SDS", 1.0))
    eh = _eh(settings)
    roof2 = [{}, {"Lr": 0.5}, {"S": 0.3}, {"R": 0.5}]
    roof3 = [{"Lr": 1.6}, {"S": 1.0}, {"R": 1.6}]
    raw = [("2.3.1 (1)", {"D": 1.4})]
    for r in roof2:
        raw.append(("2.3.1 (2)", {"D": 1.2, "L": 1.6, **r}))
    for r in roof3:
        for c in ({}, {"L": f1}, {"W": 0.5}):
            raw.append(("2.3.1 (3)", {"D": 1.2, **r, **c}))
    for r in roof2:
        raw.append(("2.3.1 (4)", {"D": 1.2, "W": 1.0, "L": f1, **r}))
        raw.append(("2.3.1 (4)", {"D": 1.2, "W": 1.0, **r}))
    raw.append(("2.3.1 (5)", {"D": 0.9, "W": 1.0}))
    if "E" in present:
        for sgn in (1.0, -1.0):
            for extra in ({"L": f1, "S": 0.15}, {"L": f1}, {"S": 0.15}, {}):
                raw.append(
                    ("2.3.6 (6)", {"D": 1.2 + 0.2 * sds, "E": sgn * eh, **extra})
                )
            raw.append(("2.3.6 (7)", {"D": 0.9 - 0.2 * sds, "E": sgn * eh}))
    return _dedupe(raw, present)


def service_combos(present: set, settings: dict, gravity_wind_only: bool = True) -> list:
    """ASD-level combinations, ASCE 7-22 Sections 2.4.1 and 2.4.5.

    With gravity_wind_only (the default for the total-load deflection check)
    the 0.6D uplift and seismic combinations are left out.
    """
    sds = float(settings.get("SDS", 1.0))
    eh = _eh(settings)
    roof = [{"Lr": 1.0}, {"S": 0.7}, {"R": 1.0}]
    raw = [("2.4.1 (1)", {"D": 1.0}), ("2.4.1 (2)", {"D": 1.0, "L": 1.0})]
    for r in roof:
        raw.append(("2.4.1 (3)", {"D": 1.0, **r}))
    for r in roof:
        raw.append(("2.4.1 (4)", {"D": 1.0, "L": 0.75, **{k: 0.75 * v for k, v in r.items()}}))
    raw.append(("2.4.1 (5)", {"D": 1.0, "W": 0.6}))
    for r in [{}] + roof:
        rr = {k: 0.75 * v for k, v in r.items()}
        raw.append(("2.4.1 (6)", {"D": 1.0, "L": 0.75, "W": 0.45, **rr}))
        raw.append(("2.4.1 (6)", {"D": 1.0, "W": 0.45, **rr}))
    if not gravity_wind_only:
        raw.append(("2.4.1 (7)", {"D": 0.6, "W": 0.6}))
        if "E" in present:
            for sgn in (1.0, -1.0):
                raw.append(("2.4.5 (8)", {"D": 1.0 + 0.14 * sds, "E": sgn * 0.7 * eh}))
                for extra in ({"L": 0.75, "S": 0.1}, {"L": 0.75}, {"S": 0.1}):
                    raw.append(
                        ("2.4.5 (9)", {"D": 1.0 + 0.105 * sds, "E": sgn * 0.525 * eh, **extra})
                    )
                raw.append(("2.4.5 (10)", {"D": 0.6 - 0.14 * sds, "E": sgn * 0.7 * eh}))
    return _dedupe(raw, present)


def transient_combos(present: set, settings: dict) -> list:
    """Single transient loads for the live-load deflection check."""
    s_fac = float(settings.get("snow_service_factor", 0.7))
    raw = [
        ("L only", {"L": 1.0}),
        ("Lr only", {"Lr": 1.0}),
        ("service S only", {"S": s_fac}),
    ]
    return _dedupe(raw, present)
