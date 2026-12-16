"""Load build-ups: named groups of area loads (psf) by load type, and line loads on members from
tributary widths. Includes a small library of common dead loads and minimum live loads."""
from __future__ import annotations

from .common import DesignError, num

TYPES = ["D", "L", "Lr", "S", "R", "W", "E"]

# typical weights, psf (after ASCE 7-22 Table C3.1-1 and common practice); always confirm for the project
DEAD = [
    ("Roofing", [("Asphalt shingles", 2.0), ("Built-up roofing, 3-ply with gravel", 5.5), ("Single-ply membrane", 1.0), ("Clay tile", 12.0), ("Concrete tile", 10.0),
                 ("Standing seam metal", 1.5), ("Rigid insulation, per inch", 1.5), ("Solar panels", 3.0)]),
    ("Sheathing and decking", [("Plywood or OSB, per 1/8 in", 0.4), ("1/2 in plywood", 1.5), ("5/8 in plywood", 1.9), ("3/4 in plywood", 2.3), ("1-1/8 in plywood", 3.4),
                               ("Metal deck, 20 gauge", 2.5), ("2 in wood decking", 5.0)]),
    ("Framing", [("2x6 at 16 in", 1.4), ("2x8 at 16 in", 1.9), ("2x10 at 16 in", 2.4), ("2x12 at 16 in", 2.9), ("TJI joists at 16 in", 2.5), ("Wood trusses at 24 in", 3.0),
                 ("Steel beams and joists, allowance", 6.0), ("2x4 stud wall at 16 in, per sq ft of wall", 1.1), ("2x6 stud wall at 16 in, per sq ft of wall", 1.7)]),
    ("Concrete", [("Normal-weight concrete, per inch", 12.5), ("Lightweight concrete, per inch", 9.5), ("Gypsum concrete topping, per inch", 9.5),
                  ("3 in deck + 3-1/4 in lightweight fill", 46.0), ("3 in deck + 4-1/2 in normal-weight fill", 75.0)]),
    ("Finishes", [("1/2 in gypsum board", 2.2), ("5/8 in gypsum board", 2.8), ("Hardwood flooring, 3/4 in", 4.0), ("Carpet and pad", 2.0), ("Ceramic tile on mortar bed", 16.0),
                  ("Ceramic tile, thin set", 5.0), ("Suspended acoustic ceiling", 2.0), ("Stucco, 7/8 in", 10.0), ("Batt insulation", 1.0)]),
    ("Services", [("Mechanical, electrical, plumbing", 3.0), ("Sprinklers", 2.0), ("Miscellaneous", 1.5)]),
    ("Walls (per sq ft of wall)", [("8 in CMU, grouted at 32 in", 55.0), ("8 in CMU, fully grouted", 83.0), ("Brick veneer, 4 in", 40.0), ("Exterior stud wall with stucco", 16.0),
                                   ("Interior partition, gypsum both sides", 8.0), ("Window wall, glazing", 8.0)]),
]
LIVE = [
    ("Minimum live loads, ASCE 7-22 Table 4.3-1", [
        ("Residential: all areas except stairs", "L", 40.0), ("Residential: sleeping rooms", "L", 30.0), ("Residential: uninhabitable attic with storage", "L", 20.0),
        ("Office", "L", 50.0), ("Office: lobbies and first-floor corridors", "L", 100.0), ("Corridors above first floor (office)", "L", 80.0),
        ("Partitions allowance", "L", 15.0), ("Assembly: movable seats, lobbies", "L", 100.0), ("Assembly: fixed seats", "L", 60.0),
        ("Retail: first floor", "L", 100.0), ("Retail: upper floors", "L", 75.0), ("Classrooms", "L", 40.0), ("Storage: light", "L", 125.0), ("Storage: heavy", "L", 250.0),
        ("Passenger vehicle garage", "L", 40.0), ("Stairs and exits", "L", 100.0), ("Stairs: one- and two-family", "L", 40.0), ("Balconies and decks (1.5 × area served, 100 max)", "L", 60.0),
        ("Ordinary roof", "Lr", 20.0), ("Roof used for assembly", "L", 100.0), ("Vegetative roof, not occupiable", "Lr", 20.0)]),
]


def library():
    return {"dead": [{"category": c, "items": [{"name": n, "psf": v} for n, v in items]} for c, items in DEAD],
            "live": [{"category": c, "items": [{"name": n, "type": t, "psf": v} for n, t, v in items]} for c, items in LIVE]}


def analyze(model: dict) -> dict:
    groups_in = model.get("groups") or []
    if not groups_in:
        raise DesignError("Add at least one load group.")
    groups, by_name = [], {}
    for gi, g in enumerate(groups_in):
        name = str(g.get("name") or f"Group {gi + 1}").strip()
        if name in by_name:
            raise DesignError(f"Two load groups are named '{name}'.")
        slope = num(g.get("slope"), f"{name}: roof slope", 0, 24, default=0)        # rise per 12
        k = (1 + (slope / 12) ** 2) ** 0.5
        tot = {t: 0.0 for t in TYPES}
        items = []
        for ii, it in enumerate(g.get("items") or []):
            t = str(it.get("type") or "D")
            if t not in TYPES:
                raise DesignError(f"{name}, item {ii + 1}: unknown load type '{t}'.")
            psf = num(it.get("psf") or 0, f"{name}, item {ii + 1}: load")
            mult = num(it.get("mult"), f"{name}, item {ii + 1}: multiplier", default=1)
            # dead load of a sloped roof is per square foot of surface: convert to plan area
            val = psf * mult * (k if t == "D" else 1.0)
            tot[t] += val
            items.append({"name": str(it.get("name") or ""), "type": t, "psf": psf, "mult": mult, "total": val})
        g_out = {"name": name, "slope": slope, "slope_factor": k, "items": items, "totals": {t: v for t, v in tot.items() if abs(v) > 1e-12}}
        g_out["service"] = sum(tot.values())
        groups.append(g_out)
        by_name[name] = tot
    members = []
    for mi, m in enumerate(model.get("members") or []):
        nm = str(m.get("name") or f"Member {mi + 1}")
        gname = str(m.get("group") or "")
        if gname not in by_name:
            raise DesignError(f"{nm}: load group '{gname}' is not defined.")
        w = num(m.get("width"), f"{nm}: tributary width", 0)
        L = num(m.get("length"), f"{nm}: length", 0, default=0)
        tot = by_name[gname]
        line = {t: v * w / 1000 for t, v in tot.items() if abs(v) > 1e-12}
        members.append({"name": nm, "group": gname, "width": w, "length": L, "klf": line, "total_klf": sum(line.values()),
                        "area": w * L, "kips": {t: v * L for t, v in line.items()} if L else None})
    return {"ok": True, "groups": groups, "members": members,
            "notes": ["Loads are unfactored and kept by load type so they can be entered in any member calc; the service total is a plain sum for reference only.",
                      "Dead load items on a sloped roof are weights per square foot of roof surface and are divided by the cosine of the slope to give load on plan area. Live, snow and wind items are taken on plan area as entered.",
                      "Library weights are typical values; confirm against the actual products. Minimum live loads are from ASCE 7-22 Table 4.3-1; check the adopted building code for amendments."]}
