"""AISC Shapes Database v16.0 lookup (W, HP, M, S, C, MC, WT, MT, ST, L, 2L, HSS, Pipe).

Data: steeldesign/data/shapes.json, built by tools/build_shapes.py.
"""
from __future__ import annotations

import json
import re
from functools import lru_cache
from pathlib import Path

from .common import DesignError

_DATA = Path(__file__).parent / "data" / "shapes.json"

FAMILY_LABELS = {
    "W": "W shapes", "HP": "HP shapes", "M": "M shapes", "S": "S shapes",
    "C": "C channels", "MC": "MC channels", "WT": "WT tees", "MT": "MT tees",
    "ST": "ST tees", "L": "Single angles", "2L": "Double angles",
    "HSS": "Rectangular HSS", "HSSR": "Round HSS", "PIPE": "Pipe",
}


def _key(name: str) -> str:
    return re.sub(r"\s+", "", str(name)).upper()


@lru_cache(maxsize=1)
def _table():
    data = json.loads(_DATA.read_text())
    return {_key(s["shape"]): s for s in data}, data


def get(name: str) -> dict:
    tbl, _ = _table()
    s = tbl.get(_key(name))
    if s is None:
        raise DesignError(f"Shape '{name}' is not in the AISC shapes database.")
    return s


def all_shapes(families=None) -> list:
    _, data = _table()
    if families is None:
        return list(data)
    fam = set(families)
    return [s for s in data if s["family"] in fam]


def names(families=None) -> list:
    return [s["shape"] for s in all_shapes(families)]


def nominal_depth(s: dict) -> float:
    m = re.match(r"[A-Za-z]+([\d.\-/]+)", s["shape"].replace("2L", "L"))
    tok = m.group(1).split("x")[0] if m else "0"
    try:
        if "-" in tok:
            w, f = tok.split("-")
            a, b = f.split("/")
            return float(w) + float(a) / float(b)
        return float(tok)
    except ValueError:
        return 0.0
