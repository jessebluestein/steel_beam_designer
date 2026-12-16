"""Shared constants, errors and result helpers.

Internal units: kip, inch, ksi (moments in kip-in). Member lengths are entered in feet
and converted at the edges of each module.
"""
from __future__ import annotations

import math

E = 29000.0   # ksi, modulus of elasticity of steel
G = 11200.0   # ksi, shear modulus of steel


class DesignError(ValueError):
    """Input the program cannot analyze or check. The message is shown to the user."""


def num(v, label, lo=None, hi=None, default=None):
    """Parse a user number with a friendly error."""
    if v in (None, "") and default is not None:
        return float(default)
    try:
        x = float(v)
    except (TypeError, ValueError):
        raise DesignError(f"{label} must be a number.")
    if not math.isfinite(x):
        raise DesignError(f"{label} must be a finite number.")
    if lo is not None and x < lo:
        raise DesignError(f"{label} must be at least {lo:g}.")
    if hi is not None and x > hi:
        raise DesignError(f"{label} must be at most {hi:g}.")
    return x


def check(name, demand, capacity, ref="", unit="", note="", eq="", lower_is_demand=True):
    """One design check line: demand / capacity with a DCR."""
    cap = float(capacity)
    dem = abs(float(demand))
    if cap <= 0:
        dcr = float("inf") if dem > 0 else 0.0
    else:
        dcr = dem / cap
    return {
        "name": name, "demand": round(float(demand), 4), "capacity": round(cap, 4),
        "unit": unit, "dcr": round(dcr, 4) if math.isfinite(dcr) else 99.0,
        "ok": dcr <= 1.0 + 1e-9, "ref": ref, "note": note, "eq": eq,
    }


def limit(name, value, lim, ref="", unit="", kind="min", note=""):
    """A geometric limit (e.g. minimum edge distance). kind 'min': value >= lim."""
    ok = value >= lim - 1e-9 if kind == "min" else value <= lim + 1e-9
    return {
        "name": name, "demand": round(float(value), 4), "capacity": round(float(lim), 4),
        "unit": unit, "dcr": None, "ok": bool(ok), "ref": ref, "note": note,
        "kind": kind,
    }


def summarize(checks):
    """Governing DCR and overall pass/fail for a list of checks."""
    dcrs = [c for c in checks if c.get("dcr") is not None]
    gov = max(dcrs, key=lambda c: c["dcr"]) if dcrs else None
    return {
        "ok": all(c["ok"] for c in checks),
        "max_dcr": gov["dcr"] if gov else 0.0,
        "governing": gov["name"] if gov else "",
    }


class Steps:
    """Collect calculation steps for the calc report: label, expression, value, ref."""

    def __init__(self):
        self.items = []

    def add(self, label, value, unit="", expr="", ref="", section=None):
        if isinstance(value, float):
            value = round(value, 4)
        self.items.append({"label": label, "expr": expr, "value": value, "unit": unit,
                           "ref": ref, "section": section})
        return value

    def head(self, title):
        self.items.append({"heading": title})

    def __iter__(self):
        return iter(self.items)

    def list(self):
        return list(self.items)


def frac(x, denom=16):
    """Format inches as a fraction string, e.g. 0.375 -> '3/8'."""
    from fractions import Fraction
    whole = int(math.floor(x + 1e-9))
    f = Fraction(round((x - whole) * denom), denom)
    if f == 1:
        whole, f = whole + 1, Fraction(0)
    if f == 0:
        return f"{whole}"
    return f"{whole}-{f.numerator}/{f.denominator}" if whole else f"{f.numerator}/{f.denominator}"
