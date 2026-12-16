"""Flitch beam against hand calculations (NDS wood, AISC 360-22 ASD plate, stiffness load sharing).

Run: python -m pytest tests/test_flitch.py -q
"""
import math

import numpy as np
import pytest

from steeldesign import flitch as fl
from steeldesign.common import DesignError

# (2) 2x12 DF-L No.2 with one 1/2 x 11 A36 plate, 14 ft span, 200 plf dead + 400 plf live, no self weight
BASE = dict(span=14, kind="sawn", grade="DF-L No.2", b=1.5, d=11.25, plies=2, n_plates=1, tp=0.5, dp=11, Fy=36,
            dist_loads=[dict(type="D", w=200), dict(type="L", w=400)], self_weight=False,
            bolt_dia=0.5, bolt_spacing=16, bolts_per_station=2, bolt_edge=2, end_bolts=4, plate_bears=True, bearing=3.5)
IW, SW = 3 * 11.25 ** 3 / 12, 3 * 11.25 ** 2 / 6          # 355.96 in⁴, 63.28 in³
IS, SS = 0.5 * 11 ** 3 / 12, 0.5 * 11 ** 2 / 6            # 55.458 in⁴, 10.083 in³
EIW, EIS = 1.6e6 * IW, 29e6 * IS                          # 569.5e6, 1608.3e6 lb-in²
KS, KW = EIS / (EIW + EIS), EIW / (EIW + EIS)             # 0.7385, 0.2615
KS_LT = EIS / (EIW / 1.5 + EIS)                           # 1608.3 / (379.7 + 1608.3) = 0.8090


def chk(r, start):
    return next(c for c in r["checks"] + r["limits"] if c["name"].startswith(start))


def test_simple_span_actions():
    # uniform 10 on L = 100: M = 10 x 100²/8 = 12500, EI·y = 5 x 10 x 100⁴/384 = 13,020,833, R = 500
    M, y, Rl, Rr = fl.span_actions(100, [50], w=10)
    assert M[0] == pytest.approx(12500) and y[0] == pytest.approx(5 * 10 * 100 ** 4 / 384) and Rl == Rr == 500
    # point load 60 at a = 25: Rl = 45, Rr = 15, M under the load = 45 x 25 = 1125; midspan load: PL³/48
    M, y, Rl, Rr = fl.span_actions(100, [25], points=[(60, 25)])
    assert (Rl, Rr) == (45, 15) and M[0] == pytest.approx(1125)
    assert fl.span_actions(100, [50], points=[(60, 50)])[1][0] == pytest.approx(60 * 100 ** 3 / 48)
    # triangular load, peak 12 at midspan: W = 600, M = W·L/6 = 10000 (= w0·L²/12), EI·y = W·L³/60
    M, y, Rl, Rr = fl.span_actions(100, [50, 20, 80], tri=12)
    assert M[0] == pytest.approx(12 * 100 ** 2 / 12) and y[0] == pytest.approx(600 * 100 ** 3 / 60) and Rl == pytest.approx(300)
    assert M[1] == pytest.approx(M[2]) and M[1] == pytest.approx(300 * 20 - 12 * 20 ** 3 / 300)


def test_stiffness_shares():
    r = fl.analyze(BASE)
    assert r["wood"]["I"] == pytest.approx(IW) and r["steel"]["I"] == pytest.approx(IS)
    assert r["share"]["steel"] == pytest.approx(0.7385, abs=5e-4)
    assert r["share"]["wood"] == pytest.approx(0.2615, abs=5e-4)
    assert r["share"]["steel_long"] == pytest.approx(0.8090, abs=5e-4)
    assert r["share"]["n"] == pytest.approx(29 / 1.6)


def test_wood_bending_and_shear():
    r = fl.analyze(BASE)
    # M = 600 x 14²/8 = 14700 lb-ft; wood 0.2615 x 14700 = 3844 lb-ft; fb = 3844 x 12/63.28 = 729 psi; F'b = 900 psi
    c = chk(r, "Wood bending")
    assert c["demand"] == pytest.approx(KW * 14700 * 12 / SW, rel=1e-4) and c["demand"] == pytest.approx(729, abs=1)
    assert c["capacity"] == pytest.approx(900)
    # V = 4200 lb; plate bears, so the wood takes 0.2615 x 4200 = 1098 lb; fv = 1.5 x 1098/33.75 = 48.8 psi
    v = chk(r, "Wood shear")
    assert v["demand"] == pytest.approx(1.5 * KW * 4200 / 33.75, rel=1e-4) and v["capacity"] == pytest.approx(180)


def test_plate_bending_with_long_term_dead_share():
    r = fl.analyze(BASE)
    # plate moment = 0.8090 x 4900 (D) + 0.7385 x 9800 (L) = 3964 + 7237 = 11201 lb-ft
    c = chk(r, "Steel plate bending")
    assert c["demand"] == pytest.approx(KS_LT * 4900 + KS * 9800, rel=1e-4)
    assert c["demand"] == pytest.approx(11201, abs=8)
    # Lb·d/t² = 16 x 11/0.25 = 704 > 0.08E/Fy = 64.4: F11-2 gives (1.52 - 0.274 x 704 x 36/29000)·My = 1.281·My > My
    # so first yield governs: Mn/Ω = 36000 x 10.083/1.67 = 217,365 lb-in = 18114 lb-ft (= 0.6·Fy·S)
    assert r["steel"]["state"] == "first yield"
    assert c["capacity"] == pytest.approx(36000 * SS / 1.67 / 12, rel=1e-5)
    assert c["capacity"] == pytest.approx(0.6 * 36000 * SS / 12, rel=0.003)
    # shear: 0.6 x 36000 x 5.5/1.67 = 71138 lb
    assert chk(r, "Steel plate shear")["capacity"] == pytest.approx(71138, abs=1)


def test_plate_lateral_torsional_buckling():
    # 1/4 x 12 plate, Lb = 48 in: Lb·d/t² = 48 x 12/0.0625 = 9216 > 1.9E/Fy = 1530.6 -> elastic
    # Fcr = 1.9 x 29e6/9216 = 5979 psi; Mn = Fcr·S = 5979 x 6 = 35,872 lb-in
    p = fl.plate_flexure(0.25, 12, 36000, 48)
    assert p["state"].startswith("elastic") and p["Mn"] == pytest.approx(1.9 * 29e6 / 9216 * 6, rel=1e-6)
    # 3/8 x 10, Lb = 24: ratio = 24 x 10/0.140625 = 1706.7 > 1530.6 -> elastic, Fcr = 32285 psi < Fy
    p = fl.plate_flexure(0.375, 10, 36000, 24)
    assert p["Mn"] == pytest.approx(1.9 * 29e6 / (240 / 0.140625) * 0.375 * 100 / 6, rel=1e-6)
    # 3/8 x 10, Lb = 20: ratio 1422 -> inelastic: (1.52 - 0.274 x 1422.2 x 36/29000) = 1.0363 > 1 -> first yield cap
    assert fl.plate_flexure(0.375, 10, 36000, 20)["state"] == "first yield"
    # fully braced stocky plate: capped at My, not Mp
    p = fl.plate_flexure(1.0, 6, 36000, 1)
    assert p["Mn"] == pytest.approx(36000 * 6) and p["Mp"] == pytest.approx(1.5 * p["My"])


def test_deflection_with_creep():
    r = fl.analyze(BASE)
    # live: 5 x (400/12) x 168⁴ / (384 x 2177.8e6) = 0.1588 in
    live = 5 * (400 / 12) * 168 ** 4 / (384 * (EIW + EIS))
    assert r["deflection"]["live"] == pytest.approx(live, rel=1e-4) and live == pytest.approx(0.1588, abs=2e-4)
    # dead, long term: 5 x (200/12) x 168⁴ / (384 x 1987.98e6) = 0.0870 in; total 0.2457 in against 168/240 = 0.70
    dead = 5 * (200 / 12) * 168 ** 4 / (384 * (EIW / 1.5 + EIS))
    assert r["deflection"]["dead_long"] == pytest.approx(dead, rel=1e-4)
    assert r["deflection"]["total"] == pytest.approx(live + dead, rel=1e-4)
    assert chk(r, "Total deflection")["capacity"] == pytest.approx(0.7)
    assert r["deflection"]["dead_long"] > r["deflection"]["dead_immediate"]


def test_bolt_value_sandwich_hand():
    # 1/2 in bolt, A36 plate (main, Fe = 1.5 x 58000 = 87000 psi) between two 1-1/2 in DF-L plies loaded perpendicular
    # Fes = 3157.6 psi, Re = 27.553, Rd = 3.2 x 1.25 = 4.0
    # k3 = -1 + sqrt(2 x 28.553/27.553 + 2 x 45000 x 29.553 x 0.25 / (3 x 87000 x 2.25)) = -1 + sqrt(2.0726 + 1.1323) = 0.7902
    # IIIs: Z = 2 x 0.7902 x 0.5 x 1.5 x 87000 / (29.553 x 4.0) = 872.4 lb;  Is = 2 x 0.5 x 1.5 x 3157.6/5 = 947
    bv = fl.bolt_value(0.5, 0.5, 1.5, 2, 0.5, 1, 58000)
    assert bv["planes"] == 2 and bv["mode"] == "IIIs"
    assert bv["Z"] == pytest.approx(872.4, abs=0.5)


def test_bolt_value_other_layouts():
    # steel side plates on one wood member, 1/4 in A36, 1-1/2 in main: 473.6 lb (NDS Table 12G: 470)
    assert fl.bolt_value(0.5, 0.5, 1.5, 1, 0.25, 2, 58000)["Z"] == pytest.approx(473.6, abs=0.5)
    # one ply and one plate: single shear
    one = fl.bolt_value(0.5, 0.5, 1.5, 1, 0.25, 1, 58000)
    assert one["planes"] == 1
    # three plies, two plates: 4 planes, each not better than a single-shear plane
    four = fl.bolt_value(0.5, 0.5, 1.5, 3, 0.25, 2, 58000)
    assert four["planes"] == 4 and four["layers"] == "wswsw"
    assert four["Z"] <= 4 * one["Z"] + 1e-6
    with pytest.raises(DesignError):
        fl.bolt_value(0.5, 0.5, 1.5, 4, 0.25, 1, 58000)


def test_bolt_spacing_and_bearing():
    r = fl.analyze(BASE)
    # load to move into the plate: 0.8090 x 200 + 0.7385 x 400 = 161.8 + 295.4 = 457.2 plf
    # two bolts per station: s = 2 x 872.4/457.2 x 12 = 45.8 in
    w = KS_LT * 200 + KS * 400
    assert r["bolts"]["s_required"] == pytest.approx(2 * r["bolts"]["Z"] / w * 12, rel=1e-6)
    assert r["bolts"]["s_required"] == pytest.approx(45.8, abs=0.1)
    assert chk(r, "Bolt spacing along")["ok"]
    # bearing: 4200 / (3 x 625) = 2.24 in
    assert chk(r, "Bearing length")["demand"] == pytest.approx(2.24)
    assert r["ok"] and r["governing"].startswith("Wood bending")


def test_plate_stopped_short_of_support():
    r = fl.analyze({**BASE, "plate_bears": False})
    # wood takes the whole end shear: fv = 1.5 x 4200/33.75 = 186.7 psi > 180
    assert chk(r, "Wood shear")["demand"] == pytest.approx(186.67, abs=0.01)
    # plate reaction: 0.8090 x 1400 + 0.7385 x 2800 = 1132.6 + 2067.8 = 3200 lb on 4 bolts x 872.4 = 3489 lb
    e = chk(r, "End bolts")
    assert e["demand"] == pytest.approx(KS_LT * 1400 + KS * 2800, rel=1e-4) and e["capacity"] == pytest.approx(4 * 872.4, abs=2)
    assert r["bolts"]["end_required"] == 4
    # NDS Eq. 3.4-6: de = 11.25 - 2 = 9.25; V'r = 2/3 x 180 x 3 x 9.25 x (9.25/11.25)² = 2251 lb
    assert chk(r, "Wood shear at the end bolts")["capacity"] == pytest.approx(2 / 3 * 180 * 3 * 9.25 * (9.25 / 11.25) ** 2, rel=1e-6)
    assert not r["ok"]


def test_point_load_and_duration_factor():
    # snow point load 3000 lb at midspan plus dead 100 plf: D + 0.7S governs with CD = 1.15
    m = {**BASE, "dist_loads": [dict(type="D", w=100)], "point_loads": [dict(type="S", P=3000, x=7)]}
    r = fl.analyze(m)
    # M = 100 x 196/8 + 0.7 x 3000 x 14/4 = 2450 + 7350 = 9800 lb-ft
    row = next(x for x in r["combos"] if x["combo"] == "D + 0.7S")
    assert row["M"] == pytest.approx(9800) and row["CD"] == 1.15
    c = chk(r, "Wood bending")
    assert c["capacity"] == pytest.approx(900 * 1.15)
    assert c["demand"] == pytest.approx(KW * 9800 * 12 / SW, rel=1e-4)
    # share of the point load to the plate: 0.7385 x 0.7 x 3000 = 1551 lb; Z' = 872.4 x 1.15 = 1003 -> 2 bolts
    assert r["bolts"]["point_bolts"] == 2 and r["bolts"]["point_x"] == pytest.approx(7)


def test_self_weight_lvl_and_catalog_member():
    r = fl.analyze({**BASE, "self_weight": True})
    # wood 35 pcf x 33.75/144 = 8.20 plf; steel 490 x 5.5/144 = 18.72 plf
    assert r["wood"]["plf"] == pytest.approx(35 * 33.75 / 144) and r["steel"]["plf"] == pytest.approx(490 * 5.5 / 144)
    lvl = fl.analyze({**BASE, "kind": "lvl", "grade": "2.0E LVL", "b": 1.75, "d": 11.875, "dp": 11.5})
    # F'b = 2600 x (12/11.875)^0.136 = 2603.7 psi
    assert chk(lvl, "Wood bending")["capacity"] == pytest.approx(2600 * (12 / 11.875) ** 0.136, rel=1e-6)
    cat = fl.analyze({**BASE, "member": "(2) 2x12 DF-L No.2", "kind": None})
    assert cat["wood"]["b"] == pytest.approx(3.0) and cat["wood"]["plies"] == 2


def test_limits_and_errors():
    r = fl.analyze({**BASE, "bolt_spacing": 30, "bolt_edge": 1.5})
    assert not chk(r, "Bolt spacing ≤ 24")["ok"] and not chk(r, "Wood edge distance")["ok"] and not r["ok"]
    for bad in ({"dp": 12}, {"Fy": 42}, {"bolt_dia": 0.55}, {"dist_loads": [], "point_loads": []}, {"n_plates": 4},
                {"dist_loads": [dict(type="W", w=100)]}, {"kind": "glulam", "grade": "24F-V4 DF", "b": 5.125, "d": 12}):
        with pytest.raises(DesignError):
            fl.analyze({**BASE, **bad})
