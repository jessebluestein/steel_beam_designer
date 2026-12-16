"""Reinforced masonry lintel (TMS 402-16 strength design) against hand calculations.

Run: python -m pytest tests/test_masonrybeam.py -q
"""
import math

import pytest

from steeldesign import masonrybeam as mb
from steeldesign.common import DesignError

# 8 in CMU, two courses (b = 7.625, h = 16, d = 13), f'm = 2000 psi, 2 #5 (0.62 in²), 6 ft opening, 8 in bearing,
# 50 psf wall 10 ft high above (arching), 300 plf dead + 400 plf live
BASE = dict(clear_span=6, bearing=8, width=8, courses=2, fm=2000, fy=60, bars_n=2, bar_size="#5", d=13,
            wall_psf=50, wall_height=10, arching=True, dist_loads=[dict(type="D", w=300), dict(type="L", w=400)])
L = 6 + 8 / 12            # min(6 + 16/12, 6 + 8/12) = 6.667 ft
SW = 83 * 16 / 12         # fully grouted 8 in CMU, 83 psf x 1.333 ft = 110.67 plf


def chk(r, start):
    return next(c for c in r["checks"] + r["limits"] if c["name"].startswith(start))


def test_span_and_loads():
    r = mb.analyze(BASE)
    assert r["L"] == pytest.approx(L) and r["section"]["plf"] == pytest.approx(SW)
    assert r["arching"] and r["wall"]["w0"] == pytest.approx(50 * L / 2)       # triangle peak 166.7 plf
    # M_D = (110.67 + 300) x 6.667²/8 + 166.67 x 6.667²/12 = 2281.5 + 617.3 = 2898.8 lb-ft; M_L = 400 x 44.44/8 = 2222.2
    MD = (SW + 300) * L ** 2 / 8 + 50 * L / 2 * L ** 2 / 12
    ML = 400 * L ** 2 / 8
    assert MD == pytest.approx(2898.8, abs=0.5)
    assert r["flexure"]["Mu"] == pytest.approx((1.2 * MD + 1.6 * ML) / 1000, rel=1e-4)        # 7.034 kip-ft
    assert r["flexure"]["Mu"] == pytest.approx(7.034, abs=0.002)
    # V_D = 410.67 x 3.333 + 166.67 x 6.667/4 = 1368.9 + 277.8 = 1646.7 lb; V_L = 1333.3; Vu = 4.109 kip
    assert r["shear"]["Vu"] == pytest.approx((1.2 * 1646.7 + 1.6 * 1333.3) / 1000, abs=0.001)


def test_span_limited_by_depth():
    # 16 in bearing: clear + h = 7.333 ft < clear + bearing = 7.333 ... use 24 in bearing: min(6 + 1.333, 6 + 2) = 7.333
    assert mb.analyze({**BASE, "bearing": 24})["L"] == pytest.approx(6 + 16 / 12)


def test_flexure_and_reinforcement_limits():
    r = mb.analyze(BASE)
    # a = 0.62 x 60/(0.80 x 2 x 7.625) = 37.2/12.2 = 3.049 in; Mn = 37.2 x (13 - 1.525) = 426.9 kip-in = 35.57 kip-ft
    a = 37.2 / 12.2
    assert r["flexure"]["a"] == pytest.approx(a) and a == pytest.approx(3.049, abs=1e-3)
    assert r["flexure"]["Mn"] == pytest.approx(37.2 * (13 - a / 2) / 12) and r["flexure"]["Mn"] == pytest.approx(35.57, abs=0.01)
    assert chk(r, "Flexure")["capacity"] == pytest.approx(0.9 * 35.574, abs=0.01)
    # steel strain: c = a/0.8 = 3.811; εs = 0.0025 x (13 - 3.811)/3.811 = 0.00603 ≥ 1.5 x 60/29000 = 0.00310
    assert r["flexure"]["eps_s"] == pytest.approx(0.0025 * (13 - a / 0.8) / (a / 0.8))
    # As,max = 0.64 x 2 x 7.625 x 13 x [0.0025/(0.0025 + 0.0031034)]/60 = 126.88 x 0.44615/60 = 0.9435 in²
    assert r["flexure"]["As_max"] == pytest.approx(0.9435, abs=5e-4)
    assert chk(r, "Maximum reinforcement")["ok"]
    # Mcr = 267 psi x 7.625 x 16²/6 = 0.267 x 325.33 = 86.86 kip-in = 7.239 kip-ft; 1.3 Mcr = 9.410 < Mn
    assert r["flexure"]["Mcr"] == pytest.approx(7.239, abs=0.001)
    m = chk(r, "Minimum reinforcement")
    assert m["capacity"] == pytest.approx(9.410, abs=0.002) and m["ok"]
    over = mb.analyze({**BASE, "bar_size": "#8"})          # 1.58 in² > 0.9435
    assert not chk(over, "Maximum reinforcement")["ok"] and not over["ok"]
    assert over["flexure"]["eps_s"] < 1.5 * 60 / 29000


def test_minimum_reinforcement_exception():
    # four courses (h = 32, d = 29), 1 #4: Mn = 12 x (29 - 0.984/2) = 342.1 kip-in < 1.3 Mcr = 1.3 x 0.267 x 7.625 x 32²/6 = 451.7
    m = {**BASE, "courses": 4, "d": 29, "bars_n": 1, "bar_size": "#4", "dist_loads": [dict(type="D", w=100)]}
    r = mb.analyze(m)
    assert r["flexure"]["Mn"] * 12 == pytest.approx(12 * (29 - 12 / 12.2 / 2), rel=1e-6)
    assert 1.3 * r["flexure"]["Mcr"] * 12 == pytest.approx(451.7, abs=0.1)
    c = chk(r, "Minimum reinforcement")
    assert "4/3" in c["name"] and c["ok"] and c["capacity"] == pytest.approx(4 / 3 * r["flexure"]["As_req"], abs=1e-4)
    # As required satisfies φMn = Mu
    As = r["flexure"]["As_req"]
    assert 0.9 * As * 60 * (29 - As * 60 / 12.2 / 2) / 12 == pytest.approx(r["flexure"]["Mu"], rel=1e-6)
    heavy = mb.analyze({**m, "dist_loads": [dict(type="D", w=4000)]})
    assert not chk(heavy, "Minimum reinforcement")["ok"]


def test_shear_without_and_with_stirrups():
    r = mb.analyze(BASE)
    # Anv = 7.625 x 16 = 122 in²; √2000 = 44.72 psi; Vnm = (4 - 1.75) x 122 x 0.04472 = 12.276 kip; φVn = 9.821 kip
    assert r["shear"]["Vnm"] == pytest.approx(2.25 * 122 * math.sqrt(2000) / 1000) and r["shear"]["Vnm"] == pytest.approx(12.276, abs=0.001)
    assert chk(r, "Shear")["capacity"] == pytest.approx(9.821, abs=0.001)
    s = mb.analyze({**BASE, "stirrup_size": "#3", "stirrup_spacing": 8})
    # Vns = 0.5 x (0.11/8) x 60 x 16 = 6.6 kip; Vn = 18.876 ≤ 4 x 122 x 0.04472 = 21.82 kip
    assert s["shear"]["Vns"] == pytest.approx(6.6) and s["shear"]["Vn"] == pytest.approx(18.876, abs=0.001)
    assert chk(s, "Stirrup area")["capacity"] == pytest.approx(0.0007 * 7.625 * 16) and chk(s, "Stirrup spacing")["ok"]
    cap = mb.analyze({**BASE, "stirrup_size": "#5", "stirrup_spacing": 4})        # Vns = 37.2: capped
    assert cap["shear"]["Vn"] == pytest.approx(4 * 122 * math.sqrt(2000) / 1000)
    assert not chk(mb.analyze({**BASE, "stirrup_spacing": 12}), "Stirrup spacing")["ok"]      # > dv/2 = 8 in


def test_deflection_uncracked_and_cracked():
    r = mb.analyze(BASE)
    # Ma = 2898.8 + 2222.2 = 5121 lb-ft < Mcr = 7239: Ieff = In = 7.625 x 16³/12 = 2602.7 in⁴; Em = 900 x 2000 = 1800 ksi
    assert r["deflection"]["Ma"] == pytest.approx(5.121, abs=0.001) and r["deflection"]["Ieff"] == pytest.approx(2602.67, abs=0.01)
    # Δ = [5 w L⁴/384 + W L³/60]/(Em·I): w = 810.67 plf = 0.067556 kip/in, W = 166.67 x 6.667/2 = 555.6 lb, L = 80 in
    #   = [36030 + 4741]/(1800 x 2602.67) = 0.00870 in; limit 80/600 = 0.1333 in
    d = (5 * (SW + 700) / 12000 * 80 ** 4 / 384 + 0.5556 * 80 ** 3 / 60) / (1800 * 2602.667)
    assert r["deflection"]["defl"] == pytest.approx(d, rel=1e-3) and d == pytest.approx(0.0087, abs=1e-4)
    assert chk(r, "Deflection")["capacity"] == pytest.approx(80 / 600, abs=1e-4)
    # Icr: n = 16.11, ρn = 0.10077, k = 0.3593, kd = 4.671; Icr = 7.625 x 4.671³/3 + 9.989 x 8.329² = 259.1 + 692.9 = 952 in⁴
    assert r["deflection"]["Icr"] == pytest.approx(952, abs=1)
    hv = mb.analyze({**BASE, "dist_loads": [dict(type="D", w=600), dict(type="L", w=800)]})
    Ma, Mcr = hv["deflection"]["Ma"], hv["flexure"]["Mcr"]
    assert Ma > Mcr
    Ie = 2602.667 * (Mcr / Ma) ** 3 + hv["deflection"]["Icr"] * (1 - (Mcr / Ma) ** 3)
    assert hv["deflection"]["Ieff"] == pytest.approx(Ie, rel=1e-6) and hv["deflection"]["Icr"] < Ie < 2602.667
    other = mb.analyze({**BASE, "unreinforced_above": False, "defl_limit": 360})
    assert chk(other, "Deflection")["capacity"] == pytest.approx(80 / 360, abs=1e-4)


def test_bearing_and_geometry_limits():
    r = mb.analyze(BASE)
    # φ 0.8 f'm Abr = 0.6 x 0.8 x 2.0 x 7.625 x 8 = 58.56 kip
    assert chk(r, "Bearing at supports")["capacity"] == pytest.approx(58.56)
    assert chk(r, "Bearing length")["ok"] and chk(r, "Not a deep beam")["demand"] == pytest.approx(5.0)
    assert not chk(mb.analyze({**BASE, "bearing": 3}), "Bearing length")["ok"]
    # 2 ft opening, three courses: L = min(2 + 2, 2 + 0.667) = 2.667 ft = 32 in; L/dv = 1.33 < 2 -> deep beam
    deep = mb.analyze({**BASE, "clear_span": 2, "courses": 3, "d": 21})
    assert chk(deep, "Not a deep beam")["demand"] == pytest.approx(32 / 24, abs=1e-4) and not deep["ok"]
    # #9 bars in 6 in CMU: 1.128 > 6/8
    assert not chk(mb.analyze({**BASE, "width": 6, "bar_size": "#9", "bars_n": 1}), "Bar diameter")["ok"]


def test_no_arching_and_point_load():
    r = mb.analyze({**BASE, "wall_height": 2})           # 2 ft < L/2 + 8 in: full height, 100 plf uniform
    assert not r["arching"] and r["wall"]["w0"] == pytest.approx(100)
    MD = (SW + 300 + 100) * L ** 2 / 8
    assert r["flexure"]["Mu"] == pytest.approx((1.2 * MD + 1.6 * 400 * L ** 2 / 8) / 1000, rel=1e-4)
    off = mb.analyze({**BASE, "arching": False})
    assert off["wall"]["w0"] == pytest.approx(500)
    # 3 kip roof live point load at midspan, no other load: Mu adds 1.6 x 3 x 6.667/4 = 8.0 kip-ft
    base = mb.analyze({**BASE, "dist_loads": []})
    pt = mb.analyze({**BASE, "dist_loads": [], "point_loads": [dict(type="Lr", P=3, x=L / 2)]})
    assert pt["flexure"]["Mu"] - 1.2 / 1.4 * base["flexure"]["Mu"] == pytest.approx(1.6 * 3 * L / 4, rel=1e-3)
    assert base["flexure"]["combo"] == "1.4D"
    assert any("concentrated load" in n.lower() for n in pt["notes"])


def test_bad_input():
    for bad in ({"width": 9}, {"bar_size": "#99"}, {"mortar": "X"}, {"fm": 500}, {"dist_loads": [dict(type="W", w=10)]},
                {"d": 20}):
        with pytest.raises(DesignError):
            mb.analyze({**BASE, **bad})
