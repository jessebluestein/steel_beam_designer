"""Build steeldesign/data/shapes.json from the AISC Shapes Database v16.0 CSVs
shipped in the Apache-2.0 `steelpy` package (pip download steelpy==1.1.1).

Usage: python tools/build_shapes.py "<path to steelpy/shape files>"
"""
import csv, json, re, sys
from fractions import Fraction
from pathlib import Path

SRC = Path(sys.argv[1])
OUT = Path(__file__).resolve().parents[1] / "steeldesign" / "data" / "shapes.json"

FAMILIES = {
    "W": "W_shapes", "HP": "HP_shapes", "M": "M_shapes", "S": "S_shapes",
    "C": "C_shapes", "MC": "MC_shapes", "WT": "WT_shapes", "MT": "MT_shapes",
    "ST": "ST_shapes", "L": "L_shapes", "2L": "DBL_L_shapes",
    "HSS": "HSS_shapes", "HSSR": "HSS_R_shapes", "PIPE": "PIPE_shapes",
}
FRACTION_FAMILIES = {"L", "2L", "HSS"}


def frac_token(tok):
    parts = tok.split("_")
    if len(parts) == 1:
        return parts[0]
    if len(parts) == 2:
        return f"{parts[0]}/{parts[1]}"
    return f"{parts[0]}-{parts[1]}/{parts[2]}"


def frac_value(tok):
    parts = tok.split("_")
    if len(parts) == 1:
        return float(parts[0])
    if len(parts) == 2:
        return float(Fraction(int(parts[0]), int(parts[1])))
    return int(parts[0]) + float(Fraction(int(parts[1]), int(parts[2])))


def pretty(fam, raw):
    if fam == "PIPE":
        return raw
    if fam == "2L":
        body = raw[len("DBL_L"):]
        m = re.match(r"(.*?)(LLBB|SLBB)?$", body)
        body, orient = m.group(1), m.group(2)
        toks = body.split("X")
        name = "2L" + "x".join(frac_token(t) for t in toks[:3])
        if len(toks) > 3:
            name += "x" + frac_token(toks[3])
        if orient:
            name += orient
        return name
    prefix = re.match(r"[A-Z]+", raw).group(0)
    body = raw[len(prefix):]
    toks = body.split("X")
    if fam in FRACTION_FAMILIES:
        toks = [frac_token(t) for t in toks]
    else:
        toks = [t.replace("_", ".") for t in toks]
    return prefix + "x".join(toks)


def num(v):
    v = v.strip()
    if v in ("", "–", "-", "—"):
        return None
    try:
        return float(v)
    except ValueError:
        return v


out = []
for fam, fn in FAMILIES.items():
    with open(SRC / f"{fn}.csv", newline="", encoding="utf-8") as f:
        for row in csv.DictReader(f):
            raw = row.pop("shape")
            rec = {"shape": pretty(fam, raw), "family": fam}
            for k, v in row.items():
                rec[k] = num(v)
            rec["W"] = rec.pop("weight")
            rec["A"] = rec.pop("area")
            if fam in ("HSS",):
                t = rec["tdes"]
                rec["b/t"] = round(rec["b"] / t, 2)
                rec["h/t"] = round(rec["h"] / t, 2)
            if fam in ("HSSR", "PIPE"):
                rec["D/t"] = round(rec["OD"] / rec["tdes"], 2)
            if fam == "2L":
                body = raw[len("DBL_L"):].rstrip("LBS")
                toks = body.split("X")
                rec["gap"] = frac_value(toks[3]) if len(toks) > 3 else 0.0
                rec["orient"] = "SLBB" if raw.endswith("SLBB") else "LLBB"
            if fam in ("W", "HP", "M", "S"):
                rec["bf/2tf"] = round(rec["bf"] / (2 * rec["tf"]), 2)
                h = rec["d"] - 2 * rec["k"]
                rec["h/tw"] = round(h / rec["tw"], 2)
                rec["kdes"] = rec["k"]
            out.append(rec)

OUT.write_text(json.dumps(out, separators=(",", ":")))
print(len(out), "shapes ->", OUT)
