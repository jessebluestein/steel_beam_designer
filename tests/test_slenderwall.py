"""Slender concrete wall against a hand calculation (ACI 318-19 Section 11.8).

Run: python -m pytest tests/test_slenderwall.py -q

Hand example: lc = 20 ft, no parapet, h = 6 in, 12 in strip, f'c = 4000 psi, fy = 60 ksi,
#5 at 12 in at the centre (As = 0.31 in², d = 3 in), roof dead load 300 plf at e = 3 in,
wind 30 psf, no seismic. Wall weight = 150 × 6/12 = 75 psf.
"""
import json
import math

import pytest

from steeldesign import slenderwall as sw
from steeldesign.common import DesignError

BASE = dict(lc=20, parapet=0, h=6, strip=12, fc=4000, fy=60, wc=150, bar_size="#5", bar_spacing=12, layers="center",
            PD=300, PLr=0, PL=0, PS=0, ecc=3, wind=30, seismic_mode="none")


def chk(r, name):
    return next(c for c in r["checks"] + r["limits"] if c["name"].startswith(name))


def combo(r, name):
    return next(c for c in r["combos"] if c["name"] == name)


def test_governing_combo_by_hand():
    r = sw.analyze(BASE)
    c = combo(r, "1.2D + W")
    # Pu = 1.2 (300 + 75 × 20/2) = 1.2 × 1050 = 1260 lb
    assert c["Pu"] == pytest.approx(1.26, rel=1e-9)
    # Mua = 30 plf × 20²/8 + 360 lb × 3 in / 2 = 1500 lb-ft + 540 lb-in = 18.54 k-in = 1.545 k-ft
    assert c["Mua"] == pytest.approx(18.54 / 12, rel=1e-9)
    # Ase,w = 0.31 + (1.26/60)(6/(2×3)) = 0.331 in²
    assert c["Ase"] == pytest.approx(0.331, rel=1e-9)
    # a = 0.331 × 60 / (0.85 × 4 × 12) = 0.4868 in;  c = 0.4868/0.85 = 0.5727 in
    assert c["a"] == pytest.approx(0.4868, rel=1e-3) and c["c"] == pytest.approx(0.5727, rel=1e-3)
    # Ec = 57 √4000 = 3605 ksi, n = 29000/3605 = 8.044
    # Icr = 8.044 × 0.331 × (3 − 0.5727)² + 12 × 0.5727³/3 = 15.69 + 0.75 = 16.44 in⁴
    assert r["section"]["Ec"] == pytest.approx(3605.0, rel=1e-4)
    assert c["Icr"] == pytest.approx(16.44, rel=1e-3)
    # 5 Pu lc²/(0.75 × 48 Ec Icr) = 5 × 1.26 × 240² / (36 × 3605 × 16.44) = 362 880 / 2 133 600 = 0.1701
    # Mu = 18.54 / (1 − 0.1701) = 22.34 k-in = 1.862 k-ft
    assert c["magnifier"] == pytest.approx(1 / (1 - 0.1701), rel=1e-3)
    assert c["Mu"] == pytest.approx(22.34 / 12, rel=1e-3)
    # the closed form equals the iteration Mu = Mua + Pu Δu, Δu = 5 Mu lc²/(0.75 × 48 Ec Icr)
    Mu = 18.54
    for _ in range(60):
        Mu = 18.54 + 1.26 * 5 * Mu * 240 ** 2 / (0.75 * 48 * 3605.0 * 16.44)
    assert c["Mu"] * 12 == pytest.approx(Mu, rel=1e-3)
    assert c["delta_u"] == pytest.approx((22.34 - 18.54) / 1.26, rel=2e-3)
    # εt = 0.003 (3 − 0.5727)/0.5727 = 0.0127 → φ = 0.9;  φMn = 0.9 × 0.331 × 60 × (3 − 0.2434) = 49.27 k-in
    assert c["eps_t"] == pytest.approx(0.01272, rel=1e-3) and c["phi"] == pytest.approx(0.9)
    assert c["phiMn"] == pytest.approx(49.27 / 12, rel=1e-3)
    assert r["governing_combo"] == "1.2D + W"
    f = chk(r, "Flexure")
    assert f["dcr"] == pytest.approx(22.34 / 49.27, rel=2e-3) and f["ok"]


def test_section_conditions_11_8_1_1():
    r = sw.analyze(BASE)
    # Mcr = fr Ig/yt = 7.5 √4000 psi × (12 × 6³/12) / 3 = 474.3 × 216/3 = 34 153 lb-in = 2.846 k-ft
    assert r["section"]["Mcr"] == pytest.approx(34.153 / 12, rel=1e-4)
    # lowest φMn is in 0.9D + W: Pu = 0.945, Ase = 0.32575, a = 0.4790, φMn = 0.9 × 0.32575 × 60 × 2.7605 = 48.56 k-in
    m = chk(r, "φMn ≥ Mcr")
    assert m["demand"] == pytest.approx(48.56 / 12, rel=1e-3) and m["ok"]
    # axial stress: 1.4D → 1.4 × 1050 / 72 = 20.4 psi against 0.06 × 4000 = 240 psi
    a = chk(r, "Axial stress")
    assert a["demand"] == pytest.approx(20.417, rel=1e-3) and a["capacity"] == pytest.approx(240)
    # tension-controlled: εty + 0.003 = 60/29000 + 0.003 = 0.005069
    t = chk(r, "Tension-controlled")
    assert t["capacity"] == pytest.approx(5.069, rel=1e-3) and t["ok"]


def test_service_deflection_uncracked():
    r = sw.analyze(BASE)
    s = r["service"][0]
    # D + 0.42W: Ps = 1050 lb; Msa = 0.42 × 18 + 0.3 × 3/2 = 8.01 k-in
    assert s["name"] == "D + 0.42W" and s["Ps"] == pytest.approx(1.05) and s["Msa"] == pytest.approx(8.01 / 12)
    # Δcr = 5 × 34.153 × 240² / (48 × 3605 × 216) = 0.2632 in; 2/3 Mcr = 22.77 k-in > Ma → Δs = (Ma/Mcr) Δcr
    # Ma = Msa / (1 − Ps Δcr/Mcr) = 8.01 / (1 − 1.05 × 0.2632/34.153) = 8.075 k-in;  Δs = 8.075/34.153 × 0.2632 = 0.0622 in
    assert s["delta_cr"] == pytest.approx(0.2632, rel=1e-3)
    assert s["Ma"] == pytest.approx(8.075 / 12, rel=1e-3) and s["delta_s"] == pytest.approx(0.0622, rel=2e-3)
    assert not s["cracked"]
    d = chk(r, "Service deflection")
    assert d["capacity"] == pytest.approx(240 / 150) and d["ok"]


def test_service_deflection_cracked_branch():
    # wind 60 psf taken at full value for service: Msa = 36 + 0.45 = 36.45 k-in > 2/3 Mcr = 22.77
    r = sw.analyze({**BASE, "wind": 60, "wind_service": 1.0})
    s = r["service"][0]
    # with Ps = 1.05: Ase = 0.31 + 1.05/60 = 0.3275, a = 0.4816, c = 0.5666, Icr = 16.33 in⁴
    # Mn = 0.3275 × 60 × (3 − 0.2408) = 54.22 k-in;  Δn = 5 × 54.22 × 240²/(48 × 3605 × 16.33) = 5.527 in
    assert s["Mn"] == pytest.approx(54.22 / 12, rel=1e-3) and s["delta_n"] == pytest.approx(5.527, rel=1e-3)
    # slope = (Δn − ⅔Δcr)/(Mn − ⅔Mcr) = (5.527 − 0.1754)/(54.22 − 22.77) = 0.17015 in/k-in
    # Δs = 0.1754 + (36.45 + 1.05 Δs − 22.77) × 0.17015 → Δs = (0.1754 + 2.328)/(1 − 0.17866) = 3.048 in
    assert s["cracked"] and s["delta_s"] == pytest.approx(3.048, rel=2e-3)
    assert s["Ma"] == pytest.approx((36.45 + 1.05 * 3.048) / 12, rel=2e-3)
    assert not chk(r, "Service deflection")["ok"] and not r["ok"]


def test_parapet_seismic_and_reactions():
    r = sw.analyze({**BASE, "parapet": 3})
    # wall above mid-height now 10 + 3 = 13 ft: Pu(1.2D) = 1.2 (300 + 75 × 13) = 1530 lb
    assert combo(r, "1.2D + W")["Pu"] == pytest.approx(1.53)
    # roof reaction, 1.2D + W: 30 × 10 + 30 × 3 × (1 + 3/40) + 360 × 3/240 = 300 + 96.75 + 4.5 = 401.25 plf
    assert r["reactions"]["roof"] == pytest.approx(401.25) and r["reactions"]["roof_combo"] == "1.2D + W"
    assert r["reactions"]["base"] == pytest.approx(304.5)
    # parapet relief option: Mua = 30 (20²/8 − 3²/4) lb-ft + 0.54 k-in = 1432.5 lb-ft + 0.54 k-in
    r2 = sw.analyze({**BASE, "parapet": 3, "parapet_relief": True})
    assert combo(r2, "1.2D + W")["Mua"] == pytest.approx(1.4325 + 0.045)
    # computed seismic: Fp = max(0.4 × 1.0 × 1.0, 0.1) × 75 psf = 30 psf; (1.2 + 0.2 SDS) D + E with ρ = 1
    r3 = sw.analyze({**BASE, "wind": 0, "seismic_mode": "computed", "SDS": 1.0, "Ie": 1.0})
    assert r3["loads"]["seismic"] == pytest.approx(30)
    c = combo(r3, "1.4D + E")
    assert c["Pu"] == pytest.approx(1.4 * 1.05) and c["Mua"] == pytest.approx((18 + 1.4 * 0.3 * 1.5) / 12)
    assert combo(r3, "0.7D + E")["Pu"] == pytest.approx(0.7 * 1.05)
    # the 0.1 floor: SDS = 0.2 → 0.08 < 0.1 → 7.5 psf
    assert sw.analyze({**BASE, "seismic_mode": "computed", "SDS": 0.2})["loads"]["seismic"] == pytest.approx(7.5)


def test_minimum_steel_and_spacing():
    r = sw.analyze(BASE)        # precast (tilt-up) by default
    # ρl = 0.31/(12 × 6) = 0.00431; ρt (#4 at 12) = 0.20/72 = 0.00278; minimum 0.0010 each; spacing ≤ min(5h, 18) = 18 in
    assert chk(r, "Vertical reinforcement ratio")["demand"] == pytest.approx(0.0043, abs=1e-4)
    assert chk(r, "Vertical reinforcement ratio")["capacity"] == pytest.approx(0.0010)
    assert chk(r, "Vertical bar spacing")["capacity"] == pytest.approx(18)
    c = sw.analyze({**BASE, "construction": "cast", "horiz_size": "#4", "horiz_spacing": 18})
    # cast-in-place, bars ≤ #5: ρl ≥ 0.0012, ρt ≥ 0.0020; ρt = 0.20/(18 × 6) = 0.00185 fails; spacing ≤ min(3h, 18) = 18
    assert chk(c, "Vertical reinforcement ratio")["capacity"] == pytest.approx(0.0012)
    h = chk(c, "Horizontal reinforcement ratio")
    assert h["capacity"] == pytest.approx(0.0020) and not h["ok"]
    c6 = sw.analyze({**BASE, "construction": "cast", "bar_size": "#6"})
    assert chk(c6, "Vertical reinforcement ratio")["capacity"] == pytest.approx(0.0015)
    thin = sw.analyze({**BASE, "construction": "cast", "h": 5, "bar_spacing": 16})
    assert chk(thin, "Vertical bar spacing")["capacity"] == pytest.approx(15) and not chk(thin, "Vertical bar spacing")["ok"]
    thick = sw.analyze({**BASE, "h": 11})
    assert not chk(thick, "Layers of reinforcement")["ok"]
    assert chk(sw.analyze({**BASE, "h": 11, "layers": "each_face"}), "Layers of reinforcement")["ok"]


def test_each_face_depth_and_instability():
    r = sw.analyze({**BASE, "h": 9.25, "layers": "each_face", "cover": 1.0})
    # d = 9.25 − 1.0 − 0.625/2 = 7.9375 in; only the tension layer counts
    assert r["section"]["d"] == pytest.approx(7.9375) and r["section"]["As"] == pytest.approx(0.31)
    # a very slender, lightly reinforced strip under heavy axial load has no P-delta solution
    bad = sw.analyze({**BASE, "lc": 50, "h": 5, "bar_size": "#3", "bar_spacing": 18, "PD": 6000})
    assert not bad["ok"] and any(not c["stable"] for c in bad["combos"])
    assert chk(bad, "Flexure")["dcr"] == 99.0
    json.dumps(bad)


def test_defaults_and_errors():
    r = sw.analyze({})
    assert r["ok"] and r["steps"] and r["notes"]
    json.dumps(r)
    for k in ("Pu", "Mua", "Mu", "phiMn", "Icr", "R_roof"):
        assert all(math.isfinite(c[k]) for c in r["combos"])
    with pytest.raises(DesignError):
        sw.analyze({"bar_size": "#99"})
    with pytest.raises(DesignError):
        sw.analyze({"h": "abc"})
    with pytest.raises(DesignError):
        sw.analyze({"layers": "three"})
    with pytest.raises(DesignError):
        sw.analyze({"h": 6, "d": 7})
