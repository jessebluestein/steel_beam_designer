"""Steel grades (ASTM) with Fy and Fu, ksi. AISC Manual Table 2-4 / 2-5."""
from __future__ import annotations

from .common import DesignError

GRADES = {
    "A992": {"Fy": 50.0, "Fu": 65.0, "use": "W, WT, HP shapes"},
    "A572 Gr. 50": {"Fy": 50.0, "Fu": 65.0, "use": "shapes and plates"},
    "A913 Gr. 65": {"Fy": 65.0, "Fu": 80.0, "use": "heavy W shapes"},
    "A36": {"Fy": 36.0, "Fu": 58.0, "use": "angles, channels, plates"},
    "A500 Gr. C": {"Fy": 50.0, "Fu": 62.0, "use": "rectangular HSS", "Fy_round": 46.0},
    "A500 Gr. B": {"Fy": 46.0, "Fu": 58.0, "use": "rectangular HSS", "Fy_round": 42.0},
    "A1085": {"Fy": 50.0, "Fu": 65.0, "use": "HSS (tdes = tnom)"},
    "A53 Gr. B": {"Fy": 35.0, "Fu": 60.0, "use": "pipe"},
    "A529 Gr. 50": {"Fy": 50.0, "Fu": 70.0, "use": "channels, angles"},
}

DEFAULT_GRADE = {
    "W": "A992", "HP": "A572 Gr. 50", "M": "A36", "S": "A36", "C": "A36", "MC": "A36",
    "WT": "A992", "MT": "A36", "ST": "A36", "L": "A36", "2L": "A36",
    "HSS": "A500 Gr. C", "HSSR": "A500 Gr. C", "PIPE": "A53 Gr. B",
}

PLATE_GRADES = {
    "A36": {"Fy": 36.0, "Fu": 58.0},
    "A572 Gr. 50": {"Fy": 50.0, "Fu": 65.0},
}

ROD_GRADES = {  # anchor rods, ASTM F1554
    "F1554 Gr. 36": {"Fy": 36.0, "Fu": 58.0},
    "F1554 Gr. 55": {"Fy": 55.0, "Fu": 75.0},
    "F1554 Gr. 105": {"Fy": 105.0, "Fu": 125.0},
}


def resolve(grade: str | None, family: str, Fy=None, Fu=None) -> dict:
    """Return {'grade','Fy','Fu'} for a member of the given shape family."""
    g = grade or DEFAULT_GRADE.get(family, "A992")
    if g == "custom" or g not in GRADES:
        if Fy in (None, ""):
            raise DesignError(f"Unknown steel grade '{g}'. Pick a grade or enter Fy.")
        Fy = float(Fy)
        Fu = float(Fu) if Fu not in (None, "") else max(Fy * 1.3, 58.0)
        if not (10 <= Fy <= 100):
            raise DesignError("Fy must be between 10 and 100 ksi.")
        return {"grade": f"Fy = {Fy:g} ksi", "Fy": Fy, "Fu": Fu}
    d = GRADES[g]
    fy = d.get("Fy_round", d["Fy"]) if family in ("HSSR",) else d["Fy"]
    return {"grade": g, "Fy": fy, "Fu": d["Fu"]}


def plate(grade: str | None) -> dict:
    g = grade or "A36"
    if g not in PLATE_GRADES:
        raise DesignError(f"Unknown plate grade '{g}'.")
    return {"grade": g, **PLATE_GRADES[g]}
