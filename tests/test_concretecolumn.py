"""Reinforced concrete column against hand calculations (ACI 318-19). Engine only, no API."""
import math

import numpy as np
import pytest

from steeldesign import concretecolumn as cc
from steeldesign.common import DesignError
from steeldesign.concretebeam import flexure

# 16 x 16 in tied column, 4 #9 (one in each corner), #3 ties, 1.5 in cover, 4 ksi / Grade 60
SQ = dict(shape="rect", b=16, h=16, nx=2, ny=2, bar_size="#9", tie_size="#3", cover=1.5, fc=4000, fy=60, lu_x=0, lu_y=0,
          load_mode="factored", cases=[dict(name="U1", Pu=300, Mux=100, Muy=0)])
DP = 1.5 + 0.375 + 1.128 / 2          # 2.439 in, face to bar centre
D_ = 16 - DP                          # 13.561 in


def sq_section():
    return cc.make_section("rect", 4000, 60, cc.rect_bars(16, 16, 2, 2, DP, 1.0), b=16, h=16)


def chk(r, name):
    return next(c for c in r["checks"] + r["limits"] if c["name"].startswith(name))


def test_po_and_maximum_axial():
    r = cc.analyze(SQ)
    # Po = 0.85 × 4 × (256 − 4.00) + 60 × 4.00 = 856.8 + 240 = 1096.8 kip
    assert r["axial"]["Po"] == pytest.approx(1096.8)
    # tied: φPn,max = 0.65 × 0.80 × 1096.8 = 570.34 kip
    assert r["axial"]["phiPn_max"] == pytest.approx(0.65 * 0.80 * 1096.8)
    assert r["section"]["rho"] == pytest.approx(4.0 / 256)
    assert r["section"]["edge"] == pytest.approx(DP)
    # concentric load: ratio is Pu / φPn,max
    c = cc.ray_capacity(sq_section(), 400, 0, 0)
    assert c["ratio"] == pytest.approx(400 / 570.336, rel=1e-6) and c["axial_cap"]


def test_spiral_axial():
    r = cc.analyze(dict(shape="circ", D=20, n_bars=8, bar_size="#8", transverse="spiral", tie_spacing=2, lu_x=0, lu_y=0))
    Ag = math.pi * 400 / 4
    Po = 0.85 * 4 * (Ag - 6.32) + 60 * 6.32
    assert r["axial"]["Po"] == pytest.approx(Po)
    assert r["axial"]["phiPn_max"] == pytest.approx(0.75 * 0.85 * Po)


def test_balanced_point_by_hand():
    # εty = 60/29000 = 0.002069; cb = 0.003 / (0.003 + 0.002069) × 13.561 = 8.026 in; a = 0.85 cb = 6.822 in
    ety = 60 / 29000
    cb = 0.003 / (0.003 + ety) * D_
    a = 0.85 * cb
    Cc = 0.85 * 4 * 16 * a                                  # 371.1 kip at a/2 from the top
    fsc = min(60.0, 29000 * 0.003 * (cb - DP) / cb)         # compression bars: 60.6 → yields, 60 ksi
    Cs = 2.0 * (fsc - 0.85 * 4)                             # displaced concrete deducted: 113.2 kip
    T = 2.0 * 60                                            # tension bars at yield: 120 kip
    Pb = Cc + Cs - T                                        # ≈ 364.3 kip
    Mb = Cc * (8 - a / 2) + Cs * (8 - DP) + T * (D_ - 8)    # kip-in about the centroid
    P, Mx, My, et = cc.point(sq_section(), 0.0, cb)
    assert fsc == 60.0
    assert P == pytest.approx(Pb, rel=1e-9) and Mx == pytest.approx(Mb, rel=1e-9) and abs(My) < 1e-9
    assert et == pytest.approx(ety)
    bal = next(c for c in cc.analyze(SQ)["diagram"]["x"]["control"] if c["name"].startswith("Balanced"))
    assert bal["Pn"] == pytest.approx(Pb, rel=1e-9) and bal["Mn"] == pytest.approx(Mb / 12, rel=1e-9)
    assert bal["phi"] == pytest.approx(0.65) and bal["phiMn"] == pytest.approx(0.65 * Mb / 12, rel=1e-9)
    # the same section about y gives the same point (square, symmetric bars)
    P2, Mx2, My2, _ = cc.point(sq_section(), math.pi / 2, cb)
    assert P2 == pytest.approx(Pb) and My2 == pytest.approx(Mb) and abs(Mx2) < 1e-6


def test_phi_transition():
    ety = 60 / 29000
    assert cc.phi_factor(ety, 60) == pytest.approx(0.65) and cc.phi_factor(ety + 0.003, 60) == pytest.approx(0.90)
    assert cc.phi_factor(ety + 0.0015, 60) == pytest.approx(0.775)
    assert cc.phi_factor(ety, 60, spiral=True) == pytest.approx(0.75) and cc.phi_factor(ety + 0.0015, 60, True) == pytest.approx(0.825)
    assert cc.phi_factor(-0.001, 60) == 0.65 and cc.phi_factor(0.02, 60) == 0.9


def test_pure_bending_matches_beam_flexure():
    # the column at P = 0 is a doubly reinforced 16 x 16 beam with 2 #9 top and bottom
    Mn, c, et, phi = flexure(4000, 60, 16, 16, 16, [(2.0, D_), (2.0, DP)])
    pb = next(x for x in cc.analyze(SQ)["diagram"]["x"]["control"] if x["name"] == "Pure bending")
    assert abs(pb["Pn"]) < 1e-6
    assert pb["c"] == pytest.approx(c, rel=1e-5)
    assert pb["Mn"] == pytest.approx(Mn / 12, rel=1e-5)
    assert pb["phi"] == pytest.approx(phi) and pb["eps_t"] == pytest.approx(et, rel=1e-4)
    # a pure moment load reads the same capacity along the ray
    r = cc.ray_capacity(sq_section(), 0.0, 100.0, 0.0)
    assert r["phiMnx"] == pytest.approx(phi * Mn / 12, rel=1e-5) and r["ratio"] == pytest.approx(100 / (phi * Mn / 12), rel=1e-5)


def test_ray_capacity_on_the_uniaxial_curve():
    # the ray solution must sit on the strain-compatibility curve and keep the eccentricity
    sec = sq_section()
    r = cc.ray_capacity(sec, 300, 100, 0)
    P, Mx, _, et = cc.point(sec, 0.0, r["c"])
    phi = cc.phi_factor(et, 60)
    assert r["phiPn"] == pytest.approx(phi * P, rel=1e-6) and r["phiMnx"] == pytest.approx(phi * Mx / 12, rel=1e-6)
    assert r["phiMnx"] / r["phiPn"] == pytest.approx(100 / 300, rel=1e-6)
    assert r["ratio"] == pytest.approx(300 / (phi * P), rel=1e-6)
    out = cc.analyze(SQ)
    assert out["cases"][0]["ratio"] == pytest.approx(r["ratio"]) and out["dcr"] == pytest.approx(r["ratio"], abs=1e-4)


def test_biaxial_square_diagonal_and_symmetry():
    sec = sq_section()
    r = cc.ray_capacity(sec, 250, 80, 80)
    # equal moments on a square section with symmetric bars: neutral axis at 45 degrees
    assert r["theta"] == pytest.approx(45.0, abs=1e-3)
    assert r["phiMnx"] == pytest.approx(r["phiMny"], rel=1e-6)
    # resultant is parallel to the load: same eccentricities
    assert r["phiMnx"] / r["phiPn"] == pytest.approx(80 / 250, rel=1e-6)
    # independent fibre integration of the same neutral axis (0.02 in fibres)
    c, a = r["c"], 0.85 * r["c"]
    n = 800
    g = (np.arange(n) + 0.5) / n * 16 - 8
    X, Y = np.meshgrid(g, g)
    depth = 8 * math.sqrt(2) - (X + Y) / math.sqrt(2)          # from the compressed corner
    dA = (16 / n) ** 2
    blk = depth < a
    P = 0.85 * 4 * blk.sum() * dA
    Mx = 0.85 * 4 * (Y[blk]).sum() * dA
    for x, y in ((-1, -1), (1, -1), (1, 1), (-1, 1)):
        bx, by = x * (8 - DP), y * (8 - DP)
        d = 8 * math.sqrt(2) - (bx + by) / math.sqrt(2)
        fs = max(-60.0, min(60.0, 29000 * 0.003 * (c - d) / c)) - (0.85 * 4 if d < a else 0.0)
        P += fs
        Mx += fs * by
    assert r["Pn"] == pytest.approx(P, rel=2e-3) and r["Mnx"] == pytest.approx(Mx / 12, rel=2e-3)
    # biaxial strength lies inside the uniaxial one, and swapping the axes of a square changes nothing
    uni = cc.ray_capacity(sec, 250, 80 * math.sqrt(2), 0)
    assert r["ratio"] > uni["ratio"]
    r2 = cc.ray_capacity(sec, 250, 30, 90)
    r3 = cc.ray_capacity(sec, 250, 90, 30)
    assert r2["ratio"] == pytest.approx(r3["ratio"], rel=1e-6) and r2["phiMnx"] == pytest.approx(r3["phiMny"], rel=1e-6)


def test_rectangular_biaxial_resultant_direction():
    bars = cc.rect_bars(14, 24, 3, 4, 2.5, 0.79)
    assert len(bars) == 2 * 3 + 2 * 4 - 4
    sec = cc.make_section("rect", 5000, 60, bars, b=14, h=24)
    r = cc.ray_capacity(sec, 400, 150, 60)
    P, Mx, My, et = cc.point(sec, math.radians(r["theta"]), r["c"])
    assert My / Mx == pytest.approx(60 / 150, rel=1e-5)
    assert (Mx / 12) / P == pytest.approx(150 / 400, rel=1e-5)
    assert r["phi"] == pytest.approx(cc.phi_factor(et, 60))


def test_circular_section_against_strip_integration():
    # 20 in spiral column, 8 #8 on a 7.625 in radius; neutral axis at c = 9 in
    Rb = 10 - 1.5 - 0.375 - 0.5
    sec = cc.make_section("circ", 4000, 60, cc.circ_bars(Rb, 8, 0.79), D=20)
    c, a = 9.0, 0.85 * 9.0
    # stress block: circular segment of depth a, integrated in thin horizontal strips
    y = np.linspace(10 - a, 10, 200001)
    w = 2 * np.sqrt(np.maximum(0.0, 100 - y * y))
    area = float(np.sum((w[1:] + w[:-1]) / 2 * np.diff(y)))
    mom = float(np.sum((w[1:] * y[1:] + w[:-1] * y[:-1]) / 2 * np.diff(y)))
    P, M = 0.85 * 4 * area, 0.85 * 4 * mom
    for i in range(8):
        yb = Rb * math.cos(2 * math.pi * i / 8)
        d = 10 - yb
        fs = max(-60.0, min(60.0, 87.0 * (c - d) / c)) - (3.4 if d < a else 0.0)
        P += 0.79 * fs
        M += 0.79 * fs * yb
    Pn, Mx, My, et = cc.point(sec, 0.0, c)
    assert Pn == pytest.approx(P, rel=1e-6) and Mx == pytest.approx(M, rel=1e-6) and abs(My) < 1e-6
    assert et == pytest.approx(0.003 * (10 + Rb - c) / c)
    # closed form segment: A = R²(θ − sinθ cosθ), cos θ = (R − a)/R
    th = math.acos((10 - a) / 10)
    assert area == pytest.approx(100 * (th - math.sin(th) * math.cos(th)), rel=1e-6)
    # a round column has the same strength in every direction (8 bars: 45° symmetry)
    r0 = cc.ray_capacity(sec, 300, 120, 0)
    r45 = cc.ray_capacity(sec, 300, 120 / math.sqrt(2), 120 / math.sqrt(2))
    assert r0["ratio"] == pytest.approx(r45["ratio"], rel=1e-5)


def test_moment_magnifier_arithmetic():
    # 16 x 16, lu = 14 ft, k = 1, single curvature (M1/M2 = −1), βdns = 0.6
    Ec = 33 * 145 ** 1.5 * math.sqrt(4000) / 1000            # 3644 ksi
    Ig = 16 ** 4 / 12                                        # 5461 in⁴
    EI = 0.4 * Ec * Ig / 1.6
    Pc = math.pi ** 2 * EI / 168 ** 2
    delta = 1.0 / (1 - 300 / (0.75 * Pc))
    m = cc.magnifier(300, 100, 16, 168, Ec * Ig, 0.6, -1.0)
    assert m["Pc"] == pytest.approx(Pc) and m["Cm"] == pytest.approx(1.0)
    # M2,min = 300 × (0.6 + 0.03 × 16) / 12 = 27.0 k-ft < 100
    assert m["M2min"] == pytest.approx(27.0) and not m["min_governs"]
    assert m["delta"] == pytest.approx(delta) and m["Mc"] == pytest.approx(delta * 100)
    # double curvature, M1/M2 = +0.5: Cm = 0.6 − 0.4 × 0.5 = 0.4, δ not less than 1
    m2 = cc.magnifier(300, 100, 16, 168, Ec * Ig, 0.6, 0.5)
    assert m2["Cm"] == pytest.approx(0.4) and m2["delta"] == pytest.approx(max(1.0, 0.4 / (1 - 300 / (0.75 * Pc))))
    # minimum moment governs: Cm = 1 and Mc = δ M2,min
    m3 = cc.magnifier(300, 10, 16, 168, Ec * Ig, 0.6, 0.5)
    assert m3["min_governs"] and m3["Cm"] == 1.0 and m3["Mc"] == pytest.approx(delta * 27.0)
    assert cc.magnifier(0.76 * Pc, 100, 16, 168, Ec * Ig, 0.6, -1.0)["delta"] is None

    r = cc.analyze({**SQ, "lu_x": 14, "lu_y": 0, "beta_dns": 0.6})
    sx = r["slenderness"]["x"]
    # r = 16/√12 = 4.619 in, k lu / r = 168 / 4.619 = 36.4 > 34 − 12 = 22
    assert sx["klr"] == pytest.approx(168 / (16 / math.sqrt(12))) and sx["klr_limit"] == pytest.approx(22.0) and sx["slender"]
    assert not r["slenderness"]["y"]["slender"]
    case = r["cases"][0]
    assert case["delta_x"] == pytest.approx(delta) and case["Mcx"] == pytest.approx(delta * 100) and case["delta_y"] == 1.0
    assert case["ratio"] == pytest.approx(cc.ray_capacity(sq_section(), 300, delta * 100, 0)["ratio"])
    assert chk(r, "Stability, about x")["capacity"] == pytest.approx(0.75 * Pc, abs=1e-3)


def test_slenderness_neglected_and_limits():
    # double curvature M1/M2 = +0.5: limit = min(34 + 6, 40) = 40
    r = cc.analyze({**SQ, "lu_x": 12, "m1m2_x": 0.5, "lu_y": 12, "m1m2_y": 0.5})
    assert r["slenderness"]["x"]["klr_limit"] == pytest.approx(40.0) and not r["slenderness"]["x"]["slender"]
    assert r["cases"][0]["delta_x"] == 1.0 and r["cases"][0]["Mcx"] == pytest.approx(100)
    # very slender: Pu above 0.75 Pc fails, and δ above 1.4 is flagged
    bad = cc.analyze({**SQ, "lu_x": 45, "beta_dns": 0.6})
    assert not bad["ok"] and bad["dcr"] == 99.0 and any("above 100" in n for n in bad["notes"])
    hi = cc.analyze({**SQ, "lu_x": 26, "beta_dns": 0.6})
    lim = chk(hi, "Second-order moment, about x")
    assert lim["demand"] > 1.4 and not lim["ok"] and any("1.4" in w for w in hi["warnings"])


def test_minimum_moment_about_one_axis_at_a_time():
    # concentric load on a slender column: M2,min = 300 (0.6 + 0.48)/12 = 27 k-ft about one axis only
    r = cc.analyze({**SQ, "lu_x": 14, "lu_y": 14, "beta_dns": 0.6, "cases": [dict(name="P", Pu=300, Mux=0, Muy=0)]})
    c = r["cases"][0]
    assert sorted([c["Mcx"] > 0, c["Mcy"] > 0]) == [False, True]
    assert max(c["Mcx"], c["Mcy"]) == pytest.approx(27.0 * max(c["delta_x"], c["delta_y"]))


def test_service_loads_and_combinations():
    m = {**SQ, "load_mode": "service", "loads": [dict(type="D", P=150, Mx=30, My=0), dict(type="L", P=100, Mx=40, My=10)]}
    r = cc.analyze(m)
    by = {c["name"]: c for c in r["cases"]}
    c = by["1.2D + 1.6L"]
    assert c["Pu"] == pytest.approx(1.2 * 150 + 1.6 * 100) and c["Mux"] == pytest.approx(1.2 * 30 + 1.6 * 40) and c["Muy"] == pytest.approx(16)
    assert by["1.4D"]["Pu"] == pytest.approx(210)
    assert r["governing_case"] == "1.2D + 1.6L"
    # βdns per combination = 1.2 PD / Pu when the column is slender
    r2 = cc.analyze({**m, "lu_x": 14})
    assert {c["name"]: c for c in r2["cases"]}["1.2D + 1.6L"]["beta_dns"] == pytest.approx(180 / 340)


def test_detailing_limits():
    r = cc.analyze({**SQ, "tie_spacing": 12})
    # tie spacing ≤ min(16 × 1.128 = 18.05, 48 × 0.375 = 18, 16) = 16 in
    assert chk(r, "Tie spacing")["capacity"] == pytest.approx(16.0) and chk(r, "Tie spacing")["ok"]
    # clear spacing = 16 − 2 × 2.439 − 1.128 = 9.994 in ≥ max(1.5, 1.5 × 1.128 = 1.692)
    assert chk(r, "Clear spacing")["demand"] == pytest.approx(16 - 2 * DP - 1.128, abs=1e-4)
    assert chk(r, "Clear spacing")["capacity"] == pytest.approx(1.692)
    assert chk(r, "Longitudinal steel ratio, minimum")["demand"] == pytest.approx(1.5625)
    low = cc.analyze({**SQ, "bar_size": "#6"})                 # 4 × 0.44 / 256 = 0.69% < 1%
    assert not chk(low, "Longitudinal steel ratio, minimum")["ok"] and not low["ok"]
    sp = cc.analyze(dict(shape="circ", D=20, n_bars=5, bar_size="#8", transverse="spiral", tie_spacing=2))
    assert not chk(sp, "Number of bars")["ok"]
    # ρs = 4 Asp (Dc − dsp) / (Dc² s) with Dc = 17: 0.11 π 16.625 / (π 17²/4 × 2) = 0.01266 → 1.266%
    assert chk(sp, "Spiral volumetric ratio")["demand"] == pytest.approx(100 * 4 * 0.11 * 16.625 / (17 ** 2 * 2), abs=1e-3)
    # 0.45 (Ag/Ach − 1) f'c/fyt = 0.45 (400/289 − 1) 4/60 = 0.01152 → 1.152%
    assert chk(sp, "Spiral volumetric ratio")["capacity"] == pytest.approx(100 * 0.45 * (400 / 289 - 1) * 4 / 60, abs=1e-3)


def test_diagram_shape_and_defaults():
    r = cc.analyze({})
    d = r["diagram"]["x"]["design"]
    assert d[0][1] == pytest.approx(-0.9 * r["axial"]["Pnt"]) and d[-1] == [0.0, pytest.approx(r["axial"]["phiPn_max"])]
    assert max(p[1] for p in d) <= r["axial"]["phiPn_max"] + 1e-9
    assert r["ok"] and 0 < r["dcr"] < 1 and r["steps"] and r["notes"]
    with pytest.raises(DesignError):
        cc.analyze({"bar_size": "#99"})
    with pytest.raises(DesignError):
        cc.analyze({"load_mode": "factored", "cases": []})
