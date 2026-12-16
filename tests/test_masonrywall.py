"""Masonry wall out-of-plane against a hand calculation (TMS 402-16 Section 9.3.5).

Run: python -m pytest tests/test_masonrywall.py -q

Hand example: h = 20 ft, no parapet, 8 in CMU fully grouted (t = 7.625 in, 83 psf), f'm = 2000 psi,
Type S portland cement-lime mortar, #5 at 16 in at the centre, roof dead load 300 plf at e = 3 in,
wind 30 psf, no seismic. Per foot of wall:
  An = 12 × 7.625 = 91.5 in²,  In = 7.625³ = 443.3 in⁴,  Sn = 443.3/3.8125 = 116.28 in³
  Em = 900 × 2 = 1800 ksi,  n = 29000/1800 = 16.11,  fr = 163 psi,  Mcr = 0.163 × 116.28 = 18.95 k-in
  As = 0.31 × 12/16 = 0.2325 in²/ft,  d = 3.8125 in
"""
import json

import pytest

from steeldesign import masonrywall as mw
from steeldesign.common import DesignError

BASE = dict(lc=20, parapet=0, t_nominal=8, grouting="full", fm=2000, fy=60, mortar="PCL_MS", bar_size="#5", bar_spacing=16,
            PD=300, PLr=0, PL=0, PS=0, ecc=3, wind=30, seismic_mode="none")


def chk(r, name):
    return next(c for c in r["checks"] + r["limits"] if c["name"].startswith(name))


def combo(r, name):
    return next(c for c in r["combos"] if c["name"] == name)


def test_section_properties():
    s = mw.analyze(BASE)["section"]
    assert s["An"] == pytest.approx(91.5) and s["In"] == pytest.approx(443.32, rel=1e-4) and s["Sn"] == pytest.approx(116.28, rel=1e-4)
    assert s["Em"] == pytest.approx(1800) and s["fr"] == pytest.approx(163) and s["wall_psf"] == pytest.approx(83)
    assert s["Mcr"] == pytest.approx(18.954 / 12, rel=1e-4) and s["As"] == pytest.approx(0.2325)


def test_uncracked_second_order_by_hand():
    r = mw.analyze(BASE)
    c = combo(r, "1.2D + W")
    # Pu = 1.2 (300 + 83 × 10) = 1356 lb;  Pu/An = 1356/91.5 = 14.8 psi
    assert c["Pu"] == pytest.approx(1.356) and c["stress"] == pytest.approx(14.82, rel=1e-3)
    # first order: 30 × 20²/8 lb-ft + 360 × 3/2 lb-in = 18.0 + 0.54 = 18.54 k-in
    assert c["Mu0"] == pytest.approx(18.54 / 12)
    # 5 h²/(48 Em) = 5 × 240²/(48 × 1800) = 3.3333;  Mu = 18.54 / (1 − 1.356 × 3.3333/443.3) = 18.54/0.98980 = 18.731 k-in < Mcr
    assert not c["cracked"] and c["Mu"] == pytest.approx(18.731 / 12, rel=1e-4)
    # δu = 5 Mu h²/(48 Em In) = 3.3333 × 18.731/443.3 = 0.1408 in
    assert c["delta_u"] == pytest.approx(0.1408, rel=1e-3)
    # a = (0.2325 × 60 + 1.356/0.9)/(0.80 × 2 × 12) = 15.457/19.2 = 0.8050 in
    # φMn = 0.9 × 15.457 × (3.8125 − 0.4025) = 47.44 k-in
    assert c["a"] == pytest.approx(0.8050, rel=1e-3) and c["phiMn"] == pytest.approx(47.44 / 12, rel=1e-3)
    assert chk(r, "Flexure")["ok"]


def test_cracked_second_order_matches_iteration():
    r = mw.analyze({**BASE, "wind": 40})
    c = combo(r, "1.2D + W")
    # first order 24 + 0.54 = 24.54 k-in > Mcr
    # c = (0.2325 × 60 + 1.356)/(0.64 × 2 × 12) = 15.306/15.36 = 0.9965 in
    # Icr = 16.11 × (0.2325 + 1.356/60) × (3.8125 − 0.9965)² + 12 × 0.9965³/3 = 32.59 + 3.96 = 36.55 in⁴
    assert c["c"] == pytest.approx(0.9965, rel=1e-3) and c["Icr"] == pytest.approx(36.55, rel=1e-3)
    # Mu = [24.54 + 1.356 × 3.3333 × 18.954 × (1/443.3 − 1/36.55)] / (1 − 1.356 × 3.3333/36.55)
    #    = (24.54 − 2.151)/0.87633 = 25.549 k-in
    assert c["cracked"] and c["Mu"] == pytest.approx(25.549 / 12, rel=1e-3)
    # δu = 3.3333 × (18.954/443.3 + (25.549 − 18.954)/36.55) = 0.744 in
    assert c["delta_u"] == pytest.approx(0.744, rel=2e-3)
    # the same value by direct iteration of Mu = M0 + Pu δu
    k, In, Icr, Mcr, Mu = 3.33333, 443.32, c["Icr"], 18.954, 24.54
    for _ in range(100):
        du = k * Mu / In if Mu < Mcr else k * (Mcr / In + (Mu - Mcr) / Icr)
        Mu = 24.54 + 1.356 * du
    assert c["Mu"] * 12 == pytest.approx(Mu, rel=1e-4)


def test_moment_magnifier():
    r = mw.analyze({**BASE, "method": "magnifier"})
    c = combo(r, "1.2D + W")
    # uncracked trial: Pe = π² × 1800 × 0.75 × 443.3/240² = 102.5 kip → Mu = 18.54/(1 − 1.356/102.5) = 18.79 k-in < Mcr = 18.95
    assert not c["cracked"] and c["Mu"] == pytest.approx(18.79 / 12, rel=1e-3)
    r = mw.analyze({**BASE, "method": "magnifier", "wind": 40})
    c = combo(r, "1.2D + W")
    # cracked: Pe = π² × 1800 × 36.55/240² = 11.27 kip → ψ = 1/(1 − 1.356/11.27) = 1.1367;  Mu = 24.54 × 1.1367 = 27.90 k-in
    assert c["cracked"] and c["Mu"] == pytest.approx(27.90 / 12, rel=1e-3)


def test_axial_limit_deflection_and_max_steel():
    r = mw.analyze(BASE)
    # h/t = 240/8 = 30, not over 30 → limit 0.20 f'm = 400 psi; governing 1.4D: 1.4 × 1130/91.5 = 17.3 psi
    a = chk(r, "Axial stress")
    assert a["capacity"] == pytest.approx(400) and a["demand"] == pytest.approx(17.29, rel=1e-3)
    assert chk(mw.analyze({**BASE, "lc": 22}), "Axial stress")["capacity"] == pytest.approx(100)      # h/t = 33 → 0.05 f'm
    # service D + 0.6W: Ps = 1130 lb, Ms0 = 0.6 × 18 + 0.45 = 11.25 k-in
    # Mser = 11.25/(1 − 1.13 × 3.3333/443.3) = 11.346 k-in < Mcr;  δs = 3.3333 × 11.346/443.3 = 0.0853 in;  limit 0.007 × 240 = 1.68 in
    s = r["service"][0]
    assert s["name"] == "D + 0.6W" and s["Mser"] == pytest.approx(11.346 / 12, rel=1e-4)
    d = chk(r, "Service deflection")
    assert d["demand"] == pytest.approx(0.0853, rel=1e-3) and d["capacity"] == pytest.approx(1.68)
    # maximum steel: c = 3.8125 × 0.0025/(0.0025 + 1.5 × 60/29000) = 1.701 in
    # As,max = (0.80 × 2 × 12 × 0.80 × 1.701 − 1.13)/60 = (26.127 − 1.13)/60 = 0.4166 in²/ft
    m = chk(r, "Maximum reinforcement")
    assert m["capacity"] == pytest.approx(0.4166, rel=1e-3) and m["ok"]
    assert not chk(mw.analyze({**BASE, "bar_size": "#8", "bar_spacing": 8}), "Maximum reinforcement")["ok"]
    assert not chk(mw.analyze({**BASE, "t_nominal": 6, "bar_size": "#7"}), "Bar diameter")["ok"]       # 0.875 > 6/8


def test_partially_grouted():
    r = mw.analyze({**BASE, "grouting": "partial", "bar_spacing": 48})
    s = r["section"]
    # solid share 8/48 = 1/6: An = 12 (2 × 1.25 + 5.125/6) = 40.25 in²; In = 443.32 − (5/6) × 5.125³ = 331.15 in⁴
    assert s["An"] == pytest.approx(40.25) and s["In"] == pytest.approx(331.15, rel=1e-4)
    # weight 39 + (83 − 39)/6 = 46.3 psf; fr = 84 + (163 − 84)/6 = 97.2 psi
    assert s["wall_psf"] == pytest.approx(46.33, rel=1e-3) and s["fr"] == pytest.approx(97.17, rel=1e-3)
    # effective flange 12 × min(48, 6 × 8, 72)/48 = 12 in per ft, web 12 × 8/48 = 2 in per ft; As = 0.31/4 = 0.0775 in²/ft
    assert s["bf"] == pytest.approx(12) and s["bw"] == pytest.approx(2) and s["As"] == pytest.approx(0.0775)
    c = combo(r, "1.2D + W")
    # Pu = 1.2 (300 + 46.33 × 10) = 916 lb; a = (0.0775 × 60 + 0.916/0.9)/(0.8 × 2 × 12) = 0.2952 in, inside the face shell
    assert c["Pu"] == pytest.approx(0.916, rel=1e-3) and c["a"] == pytest.approx(0.2952, rel=1e-3)
    assert c["phiMn"] == pytest.approx(0.9 * 5.6678 * (3.8125 - 0.1476) / 12, rel=1e-3)
    # wider than 6t: 64 in spacing → flange 12 × 48/64 = 9 in per ft
    assert mw.analyze({**BASE, "grouting": "partial", "bar_spacing": 64})["section"]["bf"] == pytest.approx(9)
    # compression zone below the face shell uses the web width
    z = mw._Zone(12, 2, 1.25)
    assert z.area(2.25) == pytest.approx(17) and z.depth(17) == pytest.approx(2.25)
    assert z.centroid(2.25) == pytest.approx((15 * 0.625 + 2 * 1.75) / 17)
    assert z.inertia_about_na(2.25) == pytest.approx(12 * 2.25 ** 3 / 3 - 10 * 1.0 / 3)


def test_seismic_computed_uses_masonry_weight():
    r = mw.analyze({**BASE, "wind": 0, "seismic_mode": "computed", "SDS": 1.0, "Ie": 1.25})
    # Fp = 0.4 × 1.0 × 1.25 × 83 = 41.5 psf
    assert r["loads"]["seismic"] == pytest.approx(41.5)
    assert combo(r, "1.4D + E")["Pu"] == pytest.approx(1.4 * 1.13)
    assert mw.analyze({**BASE, "wall_psf": 90, "seismic_mode": "computed", "SDS": 1.0})["loads"]["seismic"] == pytest.approx(36)


def test_defaults_and_errors():
    r = mw.analyze({})
    assert r["ok"] and r["steps"] and r["notes"]
    json.dumps(r)
    tall = mw.analyze({"lc": 60, "bar_size": "#4", "bar_spacing": 48, "grouting": "partial", "PD": 3000})
    assert not tall["ok"]
    json.dumps(tall)
    for bad in ({"t_nominal": 7}, {"bar_spacing": 20}, {"mortar": "X"}, {"method": "fem"}, {"fm": "x"}):
        with pytest.raises(DesignError):
            mw.analyze(bad)
